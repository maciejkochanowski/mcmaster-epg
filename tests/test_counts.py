import numpy as np
import pytest

from mcmaster_epg import fitted_counts
from mcmaster_epg import validation_data as vd
from mcmaster_epg.counts import (K_POISSON, bootstrap_count_model, fit_count_model,
                                 ln_moments)

LEVELS = np.array(vd.LEVELS, dtype=float)


def test_count_summaries_cover_all_combinations():
    assert set(vd.COUNT_LN_MEAN) == set(vd.COUNT_LN_SD) == set(vd.COMBINATIONS)
    assert all(len(v) == 8 for v in vd.COUNT_LN_MEAN.values())


def test_ln_moments_against_direct_enumeration():
    # Poisson mean 1: E ln(x+1) = sum pmf * ln(x+1)
    from scipy.stats import poisson
    c = np.arange(0, 60)
    m, s, p0 = ln_moments(1.0)
    assert m[0] == pytest.approx((poisson.pmf(c, 1) * np.log1p(c)).sum())
    assert p0[0] == pytest.approx(np.exp(-1))
    assert s[0] > 0


def test_overdispersion_increases_zero_probability_and_spread():
    _, s_p, p0_p = ln_moments(5.0)
    _, s_nb, p0_nb = ln_moments(5.0, 1.5)
    assert p0_nb[0] > p0_p[0] and s_nb[0] > s_p[0]


def test_lowest_level_summary_matches_the_positive_rate():
    # one grid, T. canis, 15 eggs/g: 2 of 20 positive with one egg each
    key = ("toxocara_canis", "dog", "one_grid")
    assert vd.COUNT_LN_MEAN[key][0] == pytest.approx(0.1 * np.log(2), abs=0.005)


@pytest.mark.parametrize("recovery,k", [(0.4, 4.0), (1.0, 20.0), (0.15, 2.0)])
def test_fit_recovers_truth_from_exact_moments(recovery, k):
    factor = 15.0
    m, s, _ = ln_moments(recovery * LEVELS / factor, k)
    fit = fit_count_model(LEVELS, m, s, factor)
    assert fit.recovery == pytest.approx(recovery, rel=0.01)
    assert fit.k == pytest.approx(k, rel=0.03)
    assert fit.rss < 1e-7


def test_poisson_data_reported_as_not_overdispersed():
    m, s, _ = ln_moments(0.8 * LEVELS / 50.0)
    fit = fit_count_model(LEVELS, m, s, 50.0)
    assert fit.recovery == pytest.approx(0.8, rel=0.01)
    assert fit.k > 100 and not fit.overdispersed


@pytest.mark.parametrize("key,recovery", [
    (("toxocara_canis", "dog", "whole_chamber"), 0.40),
    (("trichuris", "dog", "whole_chamber"), 0.70),
    (("ascaris_suum", "dog", "one_grid"), 0.99),
    (("ascaris_suum", "pig", "flotation_slide"), 0.18)])
def test_fitted_recoveries_are_stable(key, recovery):
    assert fitted_counts(*key).recovery == pytest.approx(recovery, abs=0.006)


def test_count_model_reproduces_published_whole_chamber_factor_for_ascaris():
    for matrix in ("dog", "pig"):
        fit = fitted_counts("ascaris_suum", matrix, "whole_chamber")
        assert fit.factor / fit.recovery == pytest.approx(21, abs=1.0)


def test_pod_of_count_model():
    fit = fitted_counts("toxocara_canis", "dog", "whole_chamber")
    p = fit.pod(LEVELS)
    assert np.all(np.diff(p) > 0) and 0 < p[0] < p[-1] < 1
    assert fit.overdispersed and fit.k < K_POISSON


def test_bootstrap_is_reproducible_and_centred():
    fit = fitted_counts("ascaris_suum", "dog", "whole_chamber")
    a = bootstrap_count_model(fit, LEVELS, 20, n_boot=40)
    b = bootstrap_count_model(fit, LEVELS, 20, n_boot=40)
    assert np.array_equal(a, b)
    assert np.median(a[:, 0]) == pytest.approx(fit.recovery, rel=0.1)


def test_bad_input():
    with pytest.raises(ValueError):
        fit_count_model(LEVELS, [0.1] * 7, [0.1] * 8, 15)
    with pytest.raises(KeyError):
        fitted_counts("ancylostoma", "dog", "one_grid")
