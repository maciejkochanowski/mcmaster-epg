import numpy as np
import pytest
from scipy.stats import nbinom, poisson

from mcmaster_epg import (dispersion_test, estimate_epg, negative_binomial_interval,
                          poisson_interval)


@pytest.mark.parametrize("count,low,high", [
    (0, 0.0, 3.6889), (1, 0.0253, 5.5716), (5, 1.6235, 11.6683),
    (10, 4.7954, 18.3904), (100, 81.3640, 121.6271)])
def test_garwood_reference_values(count, low, high):
    lo, hi = poisson_interval(count)
    assert lo == pytest.approx(low, abs=5e-4)
    assert hi == pytest.approx(high, abs=5e-4)


def test_one_sided_zero_count_bound():
    # with conf = 0.90 two-sided, the upper limit at 0 is -ln(0.05)
    assert poisson_interval(0, 0.90)[1] == pytest.approx(2.9957, abs=1e-4)


@pytest.mark.parametrize("mu", [0.05, 0.3, 1, 2.5, 7, 15, 40, 120])
def test_exact_coverage_is_at_least_nominal(mu):
    counts = np.arange(0, int(mu + 12 * np.sqrt(mu) + 30))
    inside = [lo <= mu <= hi for lo, hi in map(poisson_interval, counts)]
    assert poisson.pmf(counts, mu)[inside].sum() >= 0.95


def test_coverage_falls_under_overdispersion():
    mu, k = 15.0, 2.0
    counts = np.arange(0, 400)
    inside = [lo <= mu <= hi for lo, hi in map(poisson_interval, counts)]
    assert nbinom.pmf(counts, k, k / (k + mu))[inside].sum() < 0.80


def test_epg_scales_with_factor():
    r = estimate_epg(4, 15)
    assert (r.total_count, r.readings, r.epg) == (4, 1, 60)
    lo, hi = poisson_interval(4)
    assert (r.ci_low, r.ci_high) == pytest.approx((15 * lo, 15 * hi))


def test_replicates_are_pooled():
    r = estimate_epg([3, 5], 50)
    assert (r.total_count, r.readings, r.epg) == (8, 2, 200)
    assert r.ci_high - r.ci_low < estimate_epg(4, 50).ci_high - estimate_epg(4, 50).ci_low


def test_zero_count():
    r = estimate_epg(0, 100)
    assert r.epg == 0 and r.ci_low == 0 and r.ci_high == pytest.approx(368.89, abs=0.01)


def test_numpy_counts_accepted():
    assert estimate_epg(np.array([2, 2]), 15).epg == 30


@pytest.mark.parametrize("bad", [-1, 2.5, [], [1, -2], True])
def test_invalid_counts(bad):
    with pytest.raises(ValueError):
        estimate_epg(bad, 15)


@pytest.mark.parametrize("bad", [0, -15])
def test_invalid_factor(bad):
    with pytest.raises(ValueError):
        estimate_epg(1, bad)


def test_dispersion_test():
    index, p = dispersion_test([5, 5, 5, 5])
    assert index == 0 and p == pytest.approx(1.0)
    index, p = dispersion_test([0, 0, 0, 40])
    assert index > 10 and p < 1e-6
    assert dispersion_test([0, 0])[1] == 1.0
    with pytest.raises(ValueError):
        dispersion_test([3])


def test_negative_binomial_interval_reduces_to_poisson():
    assert negative_binomial_interval(7, float("inf")) == poisson_interval(7)
    assert negative_binomial_interval(7, 1e9) == pytest.approx(poisson_interval(7), rel=1e-6)


def test_negative_binomial_interval_closed_form_at_zero():
    # k = 1 (geometric): P(0) = 1 / (1 + mu) = 0.025 at mu = 39
    low, high = negative_binomial_interval(0, 1.0)
    assert low == 0 and high == pytest.approx(39.0, rel=1e-6)


def test_negative_binomial_interval_is_wider_than_poisson():
    for count in (0, 1, 5, 30):
        pl, ph = poisson_interval(count)
        nl, nh = negative_binomial_interval(count, 4.0)
        assert nh > ph and nh - nl > ph - pl


@pytest.mark.parametrize("k", [0.5, 2.0, 4.4, 24.0])
@pytest.mark.parametrize("mu", [0.2, 1.5, 6, 20, 60])
def test_negative_binomial_interval_exact_coverage(mu, k):
    counts = np.arange(0, 6000)
    pmf = nbinom.pmf(counts, k, k / (k + mu))
    keep = pmf > 1e-12
    inside = [lo <= mu <= hi for lo, hi in
              (negative_binomial_interval(int(c), k) for c in counts[keep])]
    assert pmf[keep][inside].sum() >= 0.95 - 1e-9


def test_negative_binomial_interval_rejects_bad_k():
    with pytest.raises(ValueError):
        negative_binomial_interval(3, 0)


def test_epg_with_dispersion_pools_readings():
    one = estimate_epg(6, 15, k=4.0)
    two = estimate_epg([3, 3], 15, k=4.0)
    assert one.k == two.k == 4.0
    lo, hi = negative_binomial_interval(6, 8.0)
    assert (two.ci_low, two.ci_high) == pytest.approx((lo * 7.5, hi * 7.5))
    assert one.ci_high > estimate_epg(6, 15).ci_high
