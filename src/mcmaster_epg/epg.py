"""Eggs per gram from raw counts, with exact confidence limits."""

from dataclasses import dataclass
import math

from scipy.optimize import brentq
from scipy.stats import chi2, nbinom


@dataclass(frozen=True)
class EpgResult:
    total_count: int
    readings: int
    factor: float
    epg: float
    ci_low: float
    ci_high: float
    conf: float
    k: float = math.inf


def _check_count(count, conf):
    if isinstance(count, bool) or count < 0 or int(count) != count:
        raise ValueError("count must be a non-negative integer")
    if not 0 < conf < 1:
        raise ValueError("conf must be between 0 and 1")


def poisson_interval(count, conf=0.95):
    """Exact (Garwood) two-sided confidence interval for a Poisson mean."""
    _check_count(count, conf)
    alpha = 1.0 - conf
    low = 0.0 if count == 0 else chi2.ppf(alpha / 2, 2 * count) / 2
    high = chi2.ppf(1 - alpha / 2, 2 * count + 2) / 2
    return float(low), float(high)


def negative_binomial_interval(count, k, conf=0.95):
    """Exact two-sided interval for the mean of a negative binomial count with
    known dispersion k (variance = mean + mean**2 / k), by inverting the
    distribution function. k = infinity gives the Poisson interval."""
    _check_count(count, conf)
    if k <= 0:
        raise ValueError("k must be positive")
    if math.isinf(k):
        return poisson_interval(count, conf)
    alpha = 1.0 - conf

    def upper_tail(log_mu):  # P(X >= count)
        mu = math.exp(log_mu)
        return nbinom.sf(count - 1, k, k / (k + mu)) - alpha / 2

    def lower_tail(log_mu):  # P(X <= count)
        mu = math.exp(log_mu)
        return nbinom.cdf(count, k, k / (k + mu)) - alpha / 2

    low = 0.0 if count == 0 else math.exp(brentq(upper_tail, -30.0, 30.0, xtol=1e-10))
    high = math.exp(brentq(lower_tail, -30.0, 30.0, xtol=1e-10))
    return low, high


def _as_counts(counts):
    try:
        counts = list(counts)
    except TypeError:
        counts = [counts]
    if not counts:
        raise ValueError("at least one count is required")
    out = []
    for c in counts:
        if isinstance(c, bool) or c < 0 or int(c) != c:
            raise ValueError("counts must be non-negative integers")
        out.append(int(c))
    return out


def estimate_epg(counts, factor, conf=0.95, k=None):
    """EPG and its exact confidence interval.

    `counts` is one count or several replicate readings, each made with the
    same `factor`. Replicates are summed, so EPG = total * factor / readings.

    Without `k` the interval covers Poisson counting error only. With `k`
    (dispersion of single readings between samples, variance = mean +
    mean**2 / k) the interval also covers that extra variation; the sum of
    independent readings then has dispersion k * readings.

    Neither interval corrects for egg loss: use a recovery-corrected factor
    for that.
    """
    counts = _as_counts(counts)
    if factor <= 0:
        raise ValueError("factor must be positive")
    total, n = sum(counts), len(counts)
    if k is None or math.isinf(k):
        k = math.inf
        low, high = poisson_interval(total, conf)
    else:
        low, high = negative_binomial_interval(total, k * n, conf)
    scale = factor / n
    return EpgResult(total, n, float(factor), total * scale, low * scale, high * scale, conf, k)


def dispersion_test(counts):
    """Poisson index-of-dispersion test for replicate readings.

    Returns (index, p_value). A small p-value means the readings vary more
    than Poisson counting error explains (Torgerson et al. 2012,
    doi:10.1016/j.vetpar.2012.03.043), so the Poisson interval is too narrow.
    """
    counts = _as_counts(counts)
    n = len(counts)
    if n < 2:
        raise ValueError("at least two readings are required")
    mean = sum(counts) / n
    if mean == 0:
        return float("nan"), 1.0
    stat = sum((c - mean) ** 2 for c in counts) / mean
    return stat / (n - 1), float(chi2.sf(stat, n - 1))
