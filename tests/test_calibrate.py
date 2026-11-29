import math

import numpy as np
import pytest

from mcmaster_epg.calibrate import calibrate, parse_spiked, read_spiked, report
from mcmaster_epg.cli import main
from mcmaster_epg.profile import load_profile
from mcmaster_epg.report import interpret_profile

LEVELS = np.repeat([15, 25, 50, 100, 150, 200, 250, 300], 20).astype(float)


def _nb(rng, r, k, factor=15.0, levels=LEVELS):
    mu = r * levels / factor
    return rng.poisson(mu) if math.isinf(k) else rng.negative_binomial(k, k / (k + mu))


@pytest.mark.parametrize("r, k, seed", [(0.4, 4.4, 1), (0.74, math.inf, 2), (0.55, 1.5, 3)])
def test_calibration_recovers_known_parameters(r, k, seed):
    y = _nb(np.random.default_rng(seed), r, k)
    cal = calibrate(LEVELS, y, 15, n_gof=200, seed=seed)
    assert cal.recovery_ci[0] <= r <= cal.recovery_ci[1]
    lo, hi = cal.k_ci
    assert lo <= k <= hi
    assert cal.linearity_p > 0.01
    p = cal.profile
    assert p.source == "calibrated" and p.max_level == 300 and p.counts_data is not None
    (r_lo, r_hi), _ = p.ranges(0.95)
    assert r_lo < p.recovery < r_hi


def test_overdispersion_and_linearity_tests_detect_departures():
    rng = np.random.default_rng(4)
    over = calibrate(LEVELS, _nb(rng, 0.4, 1.0), 15, n_gof=100)
    assert over.overdispersion_p < 0.01
    # counts saturating with level: mean proportional to level ** 0.5
    mu = 0.4 * 100 / 15 * np.sqrt(LEVELS / 100)
    bent = calibrate(LEVELS, rng.poisson(mu), 15, n_gof=100)
    assert bent.linearity_p < 0.01 and any("not proportional" in n for n in bent.notes)


def test_unequal_replicates_and_report():
    rng = np.random.default_rng(6)
    levels = np.array([20] * 10 + [60] * 25 + [180] * 12, dtype=float)
    cal = calibrate(levels, _nb(rng, 0.5, 5.0, 50, levels), 50, n_gof=100, name="lab X")
    assert cal.profile.detection[2] == (10, 25, 12)
    text = report(cal)
    assert text.startswith("# Calibration: lab X") and "| 60 | 25 |" in text


def test_all_positive_still_gives_limits():
    rng = np.random.default_rng(7)
    levels = np.repeat([200.0, 400.0], 15)
    cal = calibrate(levels, rng.poisson(0.9 * levels / 7) + 1, 7, n_gof=50)
    assert cal.profile.detection is None and cal.curve_limits is None and cal.notes
    est, lo, hi = cal.profile.lod(0.5)
    assert lo <= est <= hi < 200


def test_limits_and_ranges_are_profile_likelihood_intervals():
    from mcmaster_epg.calibrate import k_interval, lod_interval, recovery_interval
    rng = np.random.default_rng(10)
    y = _nb(rng, 0.5, 3.0)
    cal = calibrate(LEVELS, y, 15, n_gof=0)
    p = cal.profile
    assert p.ranges(0.95)[0] == pytest.approx(cal.recovery_ci)
    assert p.ranges(0.95)[1] == pytest.approx(cal.k_ci)
    (r90, k90), (r99, k99) = p.ranges(0.90), p.ranges(0.9875)
    assert r99[0] < cal.recovery_ci[0] < r90[0] < p.recovery < r90[1] < cal.recovery_ci[1] < r99[1]
    assert p.lod(0.5) == pytest.approx(lod_interval(LEVELS, y, 15, 0.5))
    # the profile likelihood at an interval end lies chi2(1)/2 below the maximum
    from mcmaster_epg.calibrate import _fit, _profile_recovery
    _, _, _, ll = _fit(LEVELS, y, 15.0)
    assert _profile_recovery(LEVELS, y, 15.0, cal.recovery_ci[0]) == pytest.approx(ll - 1.92073, abs=1e-4)


def test_parse_semicolon_and_decimal_comma(tmp_path):
    level, count = parse_spiked("sample;level;count\na;12,5;0\nb;12,5;2\nc;50;3\n")
    assert list(level) == [12.5, 12.5, 50.0] and list(count) == [0, 2, 3]
    f = tmp_path / "s.csv"
    f.write_text("Level,Count\n25,1\n100,4\n")
    assert list(read_spiked(f)[1]) == [1, 4]
    with pytest.raises(ValueError):
        parse_spiked("x,y\n1,2\n")
    with pytest.raises(ValueError):
        calibrate([50, 50], [1, 2], 15)          # one level only
    with pytest.raises(ValueError):
        calibrate([0, 50], [0, 2], 15)           # unspiked sample


def test_calibrated_profile_in_results():
    y = _nb(np.random.default_rng(8), 0.5, 6.0)
    p = calibrate(LEVELS, y, 15, n_gof=100).profile
    rec = interpret_profile([4], p)
    assert rec["factor_corrected"] == pytest.approx(15 / p.recovery)
    assert rec["correction_source"] == "calibrated recovery" and "lod50" in rec


def test_cli_calibrate_and_use(tmp_path, capsys):
    y = _nb(np.random.default_rng(9), 0.45, 5.0)
    data = tmp_path / "spiked.csv"
    data.write_text("level,count\n" + "".join(f"{l:g},{c}\n" for l, c in zip(LEVELS, y)))
    prof = tmp_path / "lab.json"
    rep = tmp_path / "lab.md"
    assert main(["calibrate", str(data), "--variant", "whole_chamber", "--out", str(prof),
                 "--report", str(rep), "--gof-replicates", "100", "--name", "lab"]) == 0
    loaded = load_profile(prof)
    assert loaded.name == "lab" and loaded.counts_data[1] == tuple(int(v) for v in y)
    assert rep.read_text().startswith("# Calibration: lab")
    capsys.readouterr()
    main(["epg", "4", "--profile", str(prof)])
    out = capsys.readouterr().out.splitlines()
    assert out[0] == "EPG 60 (95% CI 16.3 to 153.6)" and "(calibrated recovery)" in out[1]
    assert out[-1].startswith("LOD50 ")
    main(["herd", "0", "0", "3", "9", "--profile", str(prof), "--threshold", "100",
          "--no-aggregation"])
    assert capsys.readouterr().out.startswith("4 animals, 2 positive")
    main(["lod", "--profile", str(prof), "--probability", "0.95"])
    assert "count model fitted to spiked samples" in capsys.readouterr().out
