import math

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.stats import poisson

from mcmaster_epg import validation_data as vd
from mcmaster_epg.cli import main
from mcmaster_epg.count_model_ci import COUNT_MODEL_BOOTSTRAP, COUNT_MODEL_PERCENTILES
from mcmaster_epg.counts import bootstrap_count_model, fitted_counts
from mcmaster_epg.herd import (_grid, _lp_limits, _profile_limit, _tail_matrix, aggregated_estimates, animals_needed, clopper_pearson, count_model, fraction_above,
                               events, herd_mean, high_count, mean_count_interval,
                               summarise_herd)


def test_clopper_pearson_closed_forms():
    # x = 0: upper = 1 - (alpha/2)^(1/n); x = n: lower = (alpha/2)^(1/n)
    assert clopper_pearson(0, 30)[1] == pytest.approx(1 - 0.025 ** (1 / 30))
    assert clopper_pearson(30, 30)[0] == pytest.approx(0.025 ** (1 / 30))
    lo, hi = clopper_pearson(10, 30)
    assert lo < 1 / 3 < hi


def _closed_form(q, s):
    # (q - s) / (1 - s) <= fraction above <= q / s, for one count c
    return max(0.0, (q - s) / (1 - s)), min(1.0, q / s)


@pytest.mark.parametrize("key", [("toxocara_canis", "dog", "whole_chamber"),
                                 ("ascaris_suum", "pig", "whole_chamber"),
                                 ("trichuris", "dog", "one_grid")])
def test_lp_limits_contain_every_distribution_and_beat_the_closed_form(key):
    model = count_model(key[2], *key[:2])
    rng = np.random.default_rng(7)
    for _ in range(60):
        for t in (25.0, 80.0, 200.0):
            grid = _grid(t)
            m = rng.integers(1, 5)
            idx = np.concatenate([[0], rng.choice(np.arange(1, grid.size), m, replace=False)])
            probs = rng.dirichlet(np.ones(m + 1))
            pts = grid[idx]
            truth = probs[pts >= t].sum()
            cs = events(model, t)
            q = _tail_matrix(model, pts, cs, model.recovery, model.k) @ probs
            low, high = _lp_limits(model, t, cs, q, q, model.recovery, model.k)
            assert low - 1e-6 <= truth <= high + 1e-6
            for c, qc in zip(cs, q):
                cl, ch = _closed_form(qc, model.tail(c, t))
                assert cl - 1e-4 <= low and high <= ch + 1e-4   # solver slack 1e-7 / s


def test_lp_upper_limit_is_attained():
    # 30% exactly at the threshold, the rest free of eggs: with only the
    # positive-result event the largest possible fraction is 0.3
    model = count_model("whole_chamber", "toxocara_canis", "dog")
    t = 60.0
    q = 0.3 * model.tail(1, t)
    _, high = _lp_limits(model, t, [1], [q], [q], model.recovery, model.k)
    assert high == pytest.approx(0.3, abs=1e-6)


def test_high_count_rule():
    model = count_model("whole_chamber", "ascaris_suum", "pig")
    c = high_count(model, 50)
    level = 1 - 0.05 / 4
    assert model.tail_range(c, 50, level)[1] <= 0.05 < model.tail_range(c - 1, 50, level)[1]
    # nominal method, one grid, 100 EPG: Poisson mean 1 -> P(>=3) = 0.080, P(>=4) = 0.019
    assert high_count(count_model("one_grid"), 100) == 4


def test_fraction_above_on_a_large_herd_recovers_truth():
    model = count_model("whole_chamber", "ascaris_suum", "pig")
    rng = np.random.default_rng(3)
    lam = np.where(rng.random(20000) < 0.6, 0.0, rng.gamma(2.0, 40.0, 20000))
    y = rng.poisson(model.recovery * lam / model.factor)
    res = fraction_above(y, 50, model)
    truth = (lam >= 50).mean()
    assert res["lower"] <= truth <= res["upper"] and res["consistent"]
    assert res["identified"][0] <= truth <= res["identified"][1]


def test_fraction_above_all_negative_herd():
    model = count_model("whole_chamber", "toxocara_canis", "dog")
    res = fraction_above([0] * 40, 100, model)
    assert res["lower"] == 0
    # all negative: only the positive-result event binds, so the upper limit
    # is the binomial upper limit of 0/40 divided by the lowest detection
    a_each = 0.025 / len(events(model, 100))   # half of alpha, split over the events
    q_hi = clopper_pearson(0, 40, 1 - a_each)[1]
    s_lo = res["detection_range"][0]
    assert res["upper"] == pytest.approx(q_hi / s_lo, rel=1e-6)


def test_count_model_table_matches_a_fresh_bootstrap():
    key = ("toxocara_canis", "dog", "whole_chamber")
    b = bootstrap_count_model(fitted_counts(*key), vd.LEVELS, vd.N_REPLICATES,
                              n_boot=1000, seed=2013)
    r_q, k_q = COUNT_MODEL_BOOTSTRAP[key]
    assert np.percentile(b[:, 0], COUNT_MODEL_PERCENTILES) == pytest.approx(r_q, abs=1e-4)
    assert np.percentile(b[:, 1], COUNT_MODEL_PERCENTILES) == pytest.approx(k_q, abs=1e-3)


def test_count_model_table_covers_all_combinations():
    assert set(COUNT_MODEL_BOOTSTRAP) == set(vd.COMBINATIONS)
    for key, (r_q, k_q) in COUNT_MODEL_BOOTSTRAP.items():
        fit = fitted_counts(*key)
        assert list(r_q) == sorted(r_q) and r_q[0] < fit.recovery < r_q[-1]


def test_mean_count_interval():
    y = np.array([0] * 20 + [1, 2, 4, 5, 6, 7, 8, 11, 18, 22])
    m, (lo, hi), k = mean_count_interval(y)
    assert m == pytest.approx(y.mean()) and lo < m < hi and 0 < k < 1
    # Poisson data: the profile interval is close to the exact Poisson one
    rng = np.random.default_rng(5)
    y = rng.poisson(4.0, 400)
    m, (lo, hi), k = mean_count_interval(y)
    total = y.sum()
    assert lo == pytest.approx(poisson.ppf(0.025, total) / 400, rel=0.02)
    assert hi == pytest.approx(poisson.ppf(0.975, total) / 400, rel=0.02)
    assert mean_count_interval([0] * 10)[1] == (0.0, math.inf)


def test_herd_mean_uses_recovery():
    model = count_model("whole_chamber", "toxocara_canis", "dog")
    y = [0, 0, 3, 5, 1, 0, 9, 2]
    res = herd_mean(y, model)
    assert res["mean_epg"] == pytest.approx(np.mean(y) * 15 / model.recovery)
    nominal = herd_mean(y, count_model("whole_chamber"))
    assert nominal["mean_epg"] == pytest.approx(np.mean(y) * 15)
    assert res["ci"][1] / res["ci"][0] > nominal["ci"][1] / nominal["ci"][0]


def test_animals_needed_nominal_poisson():
    # one grid, 50 EPG: P(positive) = 1 - exp(-0.5); 10% of the herd
    n, s = animals_needed(0.1, 50, count_model("one_grid"))
    p = 0.1 * (1 - math.exp(-0.5))
    assert s == pytest.approx(1 - math.exp(-0.5))
    assert (1 - p) ** n <= 0.05 < (1 - p) ** (n - 1) and n == 75


def test_animals_needed_validated_is_more_than_nominal():
    validated, _ = animals_needed(0.1, 50, count_model("whole_chamber", "toxocara_canis", "dog"))
    nominal, _ = animals_needed(0.1, 50, count_model("whole_chamber"))
    assert validated > nominal


def test_summarise_and_input_checks():
    rec = summarise_herd([0, 0, 2, 7], "whole_chamber", "trichuris", "dog", (50,))
    assert rec["animals"] == 4 and rec["positive"] == 2 and len(rec["above"]) == 1
    with pytest.raises(ValueError):
        fraction_above([0, 1], 50, count_model("whole_chamber"), conf=0.99)
    with pytest.raises(ValueError):
        fraction_above([0, -1], 50, count_model("whole_chamber"))
    with pytest.raises(ValueError):
        count_model("whole_chamber", "toxocara_canis", "pig")


def test_cli_herd_and_survey(tmp_path, capsys):
    main(["herd", "0", "0", "0", "3", "12", "--variant", "whole_chamber",
          "--species", "ascaris_suum", "--matrix", "pig", "--threshold", "50"])
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("5 animals, 2 positive (40.0%")
    assert out[4].startswith("  true EPG >= 50: ")
    assert out[5].startswith("Gamma aggregation model") and out[-1].startswith("  true EPG >= 50: ")
    f = tmp_path / "c.csv"
    f.write_text("animal,counts\na,0\nb,3\nc,12\n")
    main(["herd", "--file", str(f), "--variant", "whole_chamber", "--no-aggregation"])
    assert capsys.readouterr().out.startswith("3 animals, 2 positive")
    main(["survey", "--variant", "one_grid", "--prevalence", "0.1", "--threshold", "50"])
    assert capsys.readouterr().out.startswith("75 animals")


def test_aggregation_model_recovers_a_gamma_herd():
    # large herd from the model itself: estimates close to the truth and
    # the intervals contain it
    from scipy.stats import gamma
    model = count_model("whole_chamber", "ascaris_suum", "pig")
    rng = np.random.default_rng(21)
    n = 1500
    lam = np.where(rng.random(n) < 0.4, 0.0, rng.gamma(1.0, 120.0, n))
    y = rng.poisson(model.recovery * lam / model.factor)
    res = aggregated_estimates(y, model, (50,))
    truth = 0.6 * gamma.sf(50, 1.0, scale=120.0)
    above = res["above"][0]
    assert above["ci"][0] <= truth <= above["ci"][1]
    assert above["estimate"] == pytest.approx(truth, abs=0.04)
    assert res["prevalence_ci"][0] <= 0.6 <= res["prevalence_ci"][1]
    assert res["mean_infected_epg"] == pytest.approx(120, rel=0.25)


class _WarmStartedProfile:
    """Stand-in for herd._Aggregated whose profile, like the warm-started
    maximum, depends on the calls before it. With ll_max = 0 the profile
    minus the cutoff, g, is: `first` at the edge on the first call there,
    `repeat` on every later call there, `at_est` (if given) at the estimate,
    elsewhere cut * (1 - s^2) with s = (v - est) / (limit - est), which falls
    below the cutoff at `limit`."""

    def __init__(self, est, limit, edge, first, repeat, at_est=None, cut=1.92):
        self.est, self.limit, self.edge, self.cut = est, limit, edge, cut
        self.first, self.repeat, self.at_est = first, repeat, at_est
        self.calls = []

    def profile(self, value, quantity, threshold, start):
        self.calls.append(value)
        if value == self.edge:
            return -self.cut + (self.first if self.calls.count(value) == 1 else self.repeat)
        if value == self.est and self.at_est is not None:
            return -self.cut + self.at_est
        s = (value - self.est) / (self.limit - self.est)
        return -self.cut * s * s


def _profile_limit_before_the_fix(agg, est, cut, side):
    # herd._profile_limit up to 1.0.0 (prevalence): one check at the edge,
    # then brentq on the live profile, which evaluates the edge again
    starts = [(0.0, 0.0)] * 2

    def g(v):
        return agg.profile(v, "prevalence", None, starts) + cut

    edge, boundary = (1e-6, 0.0) if side == "lower" else (1 - 1e-6, 1.0)
    if g(edge) > 0:
        return boundary
    return brentq(g, min(edge, est), max(edge, est), xtol=1e-4)


@pytest.mark.parametrize("side, est, limit", [("lower", 0.3, 0.1), ("upper", 0.3, 0.6)])
def test_profile_limit_with_a_history_dependent_profile(side, est, limit):
    cut = 1.92
    edge, boundary = (1e-6, 0.0) if side == "lower" else (1 - 1e-6, 1.0)
    fit = (est, 1.0, 100.0, 0.0)          # (prevalence, shape, mean, ll_max)

    def stub(**kw):
        return _WarmStartedProfile(est, limit, edge, cut=cut, **kw)

    # first evaluation at the edge just below the cutoff, the repeated one
    # just above: the old logic handed brentq two ends above the cutoff
    # (the ValueError of the Helios run; checked against the 1.0.0 code too)
    with pytest.raises(ValueError, match="different signs"):
        _profile_limit_before_the_fix(stub(first=-0.01, repeat=0.01), est, cut, side)
    # now the higher of the two counts: above the cutoff, so the boundary
    agg = stub(first=-0.01, repeat=0.01)
    assert _profile_limit(agg, fit, "prevalence", None, cut, side) == boundary
    assert agg.calls == [edge, edge]
    # a lower repeated value is not kept, and the search finds the crossing;
    # brentq gets the memoised edge value instead of evaluating it again
    agg = stub(first=-0.01, repeat=-0.05)
    v = _profile_limit(agg, fit, "prevalence", None, cut, side)
    assert min(edge, est) <= v <= max(edge, est) and v == pytest.approx(limit, abs=1e-3)
    assert agg.calls.count(edge) == 2 and agg.calls.count(est) == 1
    # an optimiser failure at the estimate (below the cutoff there) broke the
    # old logic as well; the end at the estimate is now positive by construction
    with pytest.raises(ValueError, match="different signs"):
        _profile_limit_before_the_fix(stub(first=-0.5, repeat=-0.5, at_est=-1.0), est, cut, side)
    v = _profile_limit(stub(first=-0.5, repeat=-0.5, at_est=-1.0), fit, "prevalence", None, cut, side)
    assert v == pytest.approx(limit, abs=1e-3)
    # above the cutoff at the first evaluation: boundary, no second run
    agg = stub(first=0.2, repeat=-1.0)
    assert _profile_limit(agg, fit, "prevalence", None, cut, side) == boundary
    assert agg.calls == [edge]


def test_aggregated_estimates_on_a_fixed_sample_gives_ordered_limits():
    # 30 dogs; the lower limit at 150 EPG and the upper limit of prevalence
    # are at the boundary, the others are found by the search
    model = count_model("whole_chamber", "toxocara_canis", "dog")
    y = [0] * 20 + [1, 1, 2, 2, 3, 4, 5, 7, 9, 12]
    res = aggregated_estimates(y, model, (50, 150))
    lo, hi = res["prevalence_ci"]
    assert 0 <= lo <= res["prevalence"] <= hi <= 1
    for row in res["above"]:
        lo, hi = row["ci"]
        assert 0 <= lo <= row["estimate"] <= hi <= 1 and lo < hi
    assert res["above"][1]["estimate"] <= res["above"][0]["estimate"]


def test_aggregation_interval_is_inside_the_assumption_free_limits_on_average():
    model = count_model("whole_chamber", "ascaris_suum", "pig")
    y = [0] * 20 + [1, 2, 4, 5, 6, 7, 8, 11, 18, 22]
    free = fraction_above(y, 50, model)
    agg = aggregated_estimates(y, model, (50,))["above"][0]
    assert free["lower"] <= agg["estimate"] <= free["upper"]
    assert agg["ci"][1] - agg["ci"][0] < free["upper"] - free["lower"]


def test_above_profile_is_valid_beyond_the_estimate():
    # 30 pigs from the validation (true fraction >= 50 EPG 0.309): up to 1.0.1
    # the profile search started where no model gives a fraction that high,
    # stayed there and ended the interval at 0.252
    model = count_model("whole_chamber", "ascaris_suum", "pig")
    y = [0] * 20 + [1, 1, 1, 1, 2, 2, 4, 23, 46, 59]
    res = aggregated_estimates(y, model, (50,), calibrate=False, check=False)
    lo, hi = res["above"][0]["ci"]
    assert lo < res["above"][0]["estimate"] < 0.309 < hi
    from mcmaster_epg.herd import _Aggregated
    agg = _Aggregated(y, model, model.recovery, model.k)
    prev, a, mu, ll = agg.fit()
    drops = []
    for v in (0.3, 0.5, 0.8):
        starts = [(math.log(a), math.log(mu))] * 2
        drops.append(ll - agg.profile(v, "above", 50, starts))
    # a valid model at every value: finite drops that grow with the distance
    assert -1e-6 <= drops[0] < drops[1] < drops[2] < 100


def test_calibration_is_repeatable_and_never_narrower():
    model = count_model("whole_chamber", "toxocara_canis", "dog")
    y = [0] * 20 + [1, 1, 2, 2, 3, 4, 5, 7, 9, 12]
    plain = aggregated_estimates(y, model, (50,), calibrate=False, check=False)
    assert plain["calibration"]["calibrated"] is False and plain["model_check"] is None
    cal = aggregated_estimates(y, model, (50,), n_boot=40, seed=3)     # 30 animals: on by default
    again = aggregated_estimates(y, model, (50,), n_boot=40, seed=3)
    assert cal["calibration"]["calibrated"] and cal["calibration"]["n_boot"] == 40
    assert cal["above"][0]["ci"] == again["above"][0]["ci"]
    assert cal["model_check"]["gof_p"] == again["model_check"]["gof_p"]
    c0 = cal["calibration"]["cut_asymptotic"]
    assert min(cal["calibration"]["cut"].values()) >= c0
    lo0, hi0 = plain["above"][0]["ci"]
    lo1, hi1 = cal["above"][0]["ci"]
    assert lo1 <= lo0 + 1e-9 and hi1 >= hi0 - 1e-9


def test_calibration_default_depends_on_herd_size():
    from mcmaster_epg.herd import CALIBRATE_BELOW
    model = count_model("whole_chamber", "toxocara_canis", "dog")
    y = [0] * (CALIBRATE_BELOW - 5) + [1, 3, 6, 9, 14]
    res = aggregated_estimates(y, model, (), n_boot=20)
    assert res["calibration"]["calibrated"] is False and res["model_check"]["gof_p"] is not None


def test_model_check_rejects_a_bimodal_herd_and_accepts_a_gamma_herd():
    model = count_model("whole_chamber", "ascaris_suum", "pig")
    y = [0] * 30 + [1] * 15 + [2] * 5 + [60, 70, 80, 75, 90, 66, 72, 85, 61, 95]
    chk = aggregated_estimates(y, model, (50,), n_boot=100, calibrate=False)["model_check"]
    assert chk["gof_p"] < 0.05 and not chk["ok"]
    rng = np.random.default_rng(5)
    lam = np.where(rng.random(60) < 0.5, rng.gamma(0.8, 150 / 0.8, 60), 0.0)
    y = rng.poisson(model.recovery * lam / model.factor)
    chk = aggregated_estimates(y, model, (50,), n_boot=100, calibrate=False)["model_check"]
    assert chk["gof_p"] >= 0.05 and chk["ok"]


def test_cli_calibration_flags(capsys):
    args = ["herd", "0", "0", "0", "0", "1", "3", "12", "--variant", "whole_chamber",
            "--species", "ascaris_suum", "--matrix", "pig", "--threshold", "50"]
    main(args + ["--no-calibrate-intervals", "--n-boot", "20"])
    out = capsys.readouterr().out
    assert "Gamma aggregation model (negative binomial between animals):" in out
    main(args + ["--calibrate-intervals", "--n-boot", "20", "--seed", "1"])
    out = capsys.readouterr().out
    assert "calibrated by a parametric bootstrap, 20 herds" in out



def test_aggregation_model_runs_with_a_single_positive_animal():
    # 28 animals, one count of 1 (as in real pig herds): profiling the fraction
    # above a threshold at 0 gives a zero mean, which must not crash the fit
    from mcmaster_epg.profile import nominal_profile
    y = [0] * 27 + [1]
    out = aggregated_estimates(y, nominal_profile(1.0), (200, 500), n_boot=20, seed=1)
    for row in out["above"]:
        lo, hi = row["ci"]
        assert 0.0 <= lo <= row["estimate"] <= hi <= 1.0
    assert out["model_check"]["gof_p"] is not None
