import math

import numpy as np
import pytest

from mcmaster_epg import (fit_curve, fit_recovery, fitted, fitted_limits, fitted_recovery,
                          lod, pod, pod_curve)
from mcmaster_epg import validation_data as vd
from mcmaster_epg.detection import _loglik, goodness_of_fit, slope_test

LEVELS = np.array(vd.LEVELS, dtype=float)


def test_pod_limits_and_monotonicity():
    assert pod(0, 15) == 0 and pod_curve(0, 30, 0.7) == 0
    for p in (pod(LEVELS, 15, 0.5), pod_curve(LEVELS, 60, 0.6)):
        assert np.all(np.diff(p) > 0) and p[-1] < 1


@pytest.mark.parametrize("p", [0.5, 0.95])
@pytest.mark.parametrize("factor,recovery", [(100, 1), (15, 0.33), (7, 0.1)])
def test_lod_inverts_pod(p, factor, recovery):
    assert pod(lod(p, factor, recovery), factor, recovery) == pytest.approx(p)


def test_textbook_lod50():
    assert lod(0.5, 100) == pytest.approx(69.31, abs=0.01)
    assert lod(0.5, 15) == pytest.approx(10.40, abs=0.01)


def test_two_parameter_curve_contains_one_parameter_model():
    # slope 1 and lod50 = ln2 * factor / recovery reproduce the one-parameter curve
    assert pod_curve(LEVELS, lod(0.5, 50, 0.6), 1.0) == pytest.approx(pod(LEVELS, 50, 0.6))


@pytest.mark.parametrize("factor,recovery", [(100, 1.0), (50, 0.45), (15, 0.33), (7, 0.1)])
def test_one_parameter_fit_recovers_truth_from_large_sample(factor, recovery):
    n = 10**6
    fit = fit_recovery(LEVELS, np.round(pod(LEVELS, factor, recovery) * n), n, factor)
    assert fit.recovery == pytest.approx(recovery, rel=2e-3)
    assert fit.recovery_ci[0] < fit.recovery < fit.recovery_ci[1]


@pytest.mark.parametrize("lod50,slope", [(25, 0.8), (60, 0.55), (160, 1.0), (12, 1.4)])
def test_two_parameter_fit_recovers_truth_from_large_sample(lod50, slope):
    n = 10**6
    fit = fit_curve(LEVELS, np.round(pod_curve(LEVELS, lod50, slope) * n), n)
    assert fit.lod50 == pytest.approx(lod50, rel=5e-3)
    assert fit.slope == pytest.approx(slope, rel=5e-3)
    assert fit.pod(fit.lod(0.95)) == pytest.approx(0.95)


def test_one_parameter_fit_is_invariant_to_factor_scale():
    x = vd.positives(("toxocara_canis", "dog", "whole_chamber"))
    a, b = fit_recovery(LEVELS, x, 20, 15), fit_recovery(LEVELS, x, 20, 10)
    assert a.lod() == pytest.approx(b.lod(), rel=1e-6)


def test_profile_interval_of_recovery_matches_likelihood_drop():
    key = ("ascaris_suum", "pig", "two_grids")
    fit = fitted_recovery(*key)
    x = np.array(vd.positives(key), dtype=float)
    for r in fit.recovery_ci:
        assert fit.loglik - _loglik(pod(LEVELS, fit.factor, r), x, 20) == pytest.approx(1.9207, abs=1e-3)


@pytest.mark.parametrize("p", [0.5, 0.95])
def test_profile_interval_of_lod_brackets_estimate(p):
    for key in vd.COMBINATIONS:
        fit = fitted(*key)
        low, high = fit.lod_ci(p)
        assert 0 < low < fit.lod(p) < high < math.inf, key


def test_wider_confidence_gives_wider_interval():
    fit = fitted("toxocara_canis", "dog", "whole_chamber")
    l90, h90 = fit.lod_ci(0.5, 0.90)
    l99, h99 = fit.lod_ci(0.5, 0.99)
    assert l99 < l90 < fit.lod50 < h90 < h99


@pytest.mark.parametrize("key,lod50,slope", [
    (("toxocara_canis", "dog", "whole_chamber"), 25.1, 0.81),
    (("toxocara_canis", "dog", "one_grid"), 163.0, 0.87),
    (("trichuris", "dog", "flotation_slide"), 31.1, 0.64),
    (("ascaris_suum", "pig", "whole_chamber"), 13.5, 1.43)])
def test_fitted_values_are_stable(key, lod50, slope):
    fit = fitted(*key)
    assert fit.lod50 == pytest.approx(lod50, abs=0.06)
    assert fit.slope == pytest.approx(slope, abs=0.006)


def test_fitted_limits_structure():
    lim = fitted_limits("toxocara_canis", "dog", "whole_chamber")
    assert set(lim) == {"lod50", "lod95"}
    assert lim["lod50"][1] < lim["lod50"][0] < lim["lod50"][2] < lim["lod95"][0]


def test_two_parameter_fit_never_worse_than_one_parameter():
    for key in vd.COMBINATIONS:
        assert fitted(*key).loglik >= fitted_recovery(*key).loglik - 1e-6, key


def test_slope_test_flags_the_flat_curve_only():
    assert slope_test(LEVELS, vd.positives(("ascaris_suum", "dog", "two_grids")), 20) < 0.001
    assert slope_test(LEVELS, vd.positives(("trichuris", "dog", "whole_chamber")), 20) > 0.5


@pytest.mark.parametrize("x", [[0] * 8, [20] * 8])
def test_degenerate_data_rejected(x):
    with pytest.raises(ValueError):
        fit_recovery(LEVELS, x, 20, 15)
    with pytest.raises(ValueError):
        fit_curve(LEVELS, x, 20)


def test_bad_shapes_and_ranges():
    with pytest.raises(ValueError):
        fit_curve(LEVELS, [1, 2], 20)
    with pytest.raises(ValueError):
        fit_curve(LEVELS, [21] + [5] * 7, 20)
    with pytest.raises(ValueError):
        fit_curve([0] + list(LEVELS[1:]), [5] * 8, 20)
    with pytest.raises(KeyError):
        fitted("ancylostoma", "dog", "one_grid")
    with pytest.raises(ValueError):
        fitted("toxocara_canis", "dog", "one_grid").lod(1.0)


def test_one_parameter_estimator_is_nearly_unbiased_in_the_published_design():
    rng = np.random.default_rng(3)
    truth, est = 0.4, []
    for _ in range(400):
        x = rng.binomial(20, pod(LEVELS, 50, truth))
        est.append(math.log(fit_recovery(LEVELS, x, 20, 50).recovery))
    assert abs(np.mean(est) - math.log(truth)) < 0.03


def test_goodness_of_fit_is_reproducible_and_in_range():
    fit = fitted("ascaris_suum", "dog", "whole_chamber")
    p1, p2 = goodness_of_fit(fit, n_boot=200), goodness_of_fit(fit, n_boot=200)
    assert p1 == p2 and 0.2 < p1 <= 1
