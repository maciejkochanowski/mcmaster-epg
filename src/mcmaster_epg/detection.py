"""Probability of detection (POD) and limit of detection.

Two curves are fitted to spiked-sample data (positives out of n at each level)
by binomial maximum likelihood:

* one parameter:  POD = 1 - exp(-recovery * epg / factor)
  the complementary log-log model of Wilrich & Wilrich (2009, J AOAC Int
  92:1763-1772; ISO 16140-2). `factor` is the multiplication factor of the
  counting variant; recovery = 1 is the textbook Poisson model.

* two parameters: POD = 1 - exp(-ln(2) * (epg / lod50) ** slope)
  the same model with a free slope on log dose. slope = 1 is the
  one-parameter model; slope < 1 means the curve rises more slowly than
  Poisson counting alone predicts (samples differ in egg loss).

The two-parameter curve is the reported one (see validation/REPORT.md).
"""

from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import chi2

from . import validation_data as vd
from .factors import RAYNAUD_FACTORS

_LOG_R_BOUNDS = (-9.0, 5.0)
_LOG_SLOPE_BOUNDS = (-3.0, 3.0)
_LOG_LOD_BOUNDS = (math.log(1e-3), math.log(1e7))
_EPS = 1e-12
_LN2 = math.log(2.0)


def pod(epg, factor, recovery=1.0):
    """One-parameter probability that at least one egg is counted."""
    return -np.expm1(-recovery * np.asarray(epg, dtype=float) / factor)


def lod(p, factor, recovery=1.0):
    """EPG at which the one-parameter probability of detection equals p."""
    _check_p(p)
    return -math.log1p(-p) * factor / recovery


def pod_curve(epg, lod50, slope=1.0):
    """Two-parameter probability of detection."""
    epg = np.asarray(epg, dtype=float)
    with np.errstate(divide="ignore"):
        return -np.expm1(-_LN2 * np.power(epg / lod50, slope))


def _check_p(p):
    if not 0 < p < 1:
        raise ValueError("p must be between 0 and 1")


def _loglik(prob, x, n):
    """Binomial log-likelihood without the constant term."""
    prob = np.clip(prob, _EPS, 1 - _EPS)
    return float((x * np.log(prob) + (n - x) * np.log1p(-prob)).sum())


def _saturated_loglik(x, n):
    return _loglik(np.asarray(x, dtype=float) / n, x, n)


def _check_data(levels, positives, n):
    """Arrays of levels, positives and replicates (n: one number for all
    levels or one per level)."""
    levels = np.asarray(levels, dtype=float)
    x = np.asarray(positives, dtype=float)
    if levels.shape != x.shape or levels.size == 0:
        raise ValueError("levels and positives must have the same non-zero length")
    n = np.broadcast_to(np.asarray(n, dtype=float), levels.shape)
    if np.any(levels <= 0):
        raise ValueError("levels must be positive")
    if np.any(n < 1) or np.any(x < 0) or np.any(x > n):
        raise ValueError("positives must lie between 0 and the number of replicates")
    if x.sum() == 0 or np.all(x == n):
        raise ValueError("the curve is not estimable when all results are equal")
    return levels, x, n


# ------------------------------------------------------------ one parameter
@dataclass(frozen=True)
class RecoveryFit:
    recovery: float
    recovery_ci: tuple
    factor: float
    loglik: float
    deviance: float
    conf: float

    def lod(self, p=0.5):
        return lod(p, self.factor, self.recovery)

    def lod_ci(self, p=0.5):
        low, high = self.recovery_ci
        upper = lod(p, self.factor, low) if low > 0 else math.inf
        lower = lod(p, self.factor, high) if math.isfinite(high) else 0.0
        return lower, upper

    def pod(self, epg):
        return pod(epg, self.factor, self.recovery)


def fit_recovery(levels, positives, n, factor, conf=0.95):
    """One-parameter fit with a profile-likelihood interval."""
    levels, x, n = _check_data(levels, positives, n)

    def ll(log_r):
        return _loglik(pod(levels, factor, math.exp(log_r)), x, n)

    best = minimize_scalar(lambda t: -ll(t), bounds=_LOG_R_BOUNDS, method="bounded",
                           options={"xatol": 1e-10})
    log_r, ll_max = best.x, -best.fun
    cut = chi2.ppf(conf, 1) / 2

    def g(t):
        return ll_max - ll(t) - cut

    lo = math.exp(brentq(g, _LOG_R_BOUNDS[0], log_r)) if g(_LOG_R_BOUNDS[0]) > 0 else 0.0
    hi = math.exp(brentq(g, log_r, _LOG_R_BOUNDS[1])) if g(_LOG_R_BOUNDS[1]) > 0 else math.inf
    deviance = 2 * (_saturated_loglik(x, n) - ll_max)
    return RecoveryFit(math.exp(log_r), (lo, hi), float(factor), ll_max, deviance, conf)


# ------------------------------------------------------------ two parameters
@dataclass(frozen=True)
class CurveFit:
    lod50: float
    slope: float
    loglik: float
    deviance: float
    levels: tuple
    positives: tuple
    n: int

    def pod(self, epg):
        return pod_curve(epg, self.lod50, self.slope)

    def lod(self, p=0.5):
        _check_p(p)
        return self.lod50 * (-math.log1p(-p) / _LN2) ** (1 / self.slope)

    def lod_ci(self, p=0.5, conf=0.95):
        """Profile-likelihood interval for the EPG detected with probability p."""
        _check_p(p)
        levels = np.asarray(self.levels, dtype=float)
        x = np.asarray(self.positives, dtype=float)
        n = np.broadcast_to(np.asarray(self.n, dtype=float), levels.shape)
        c = -math.log1p(-p)
        cut = chi2.ppf(conf, 1) / 2

        def profile(log_lod):
            def nll(log_b):
                b = math.exp(log_b)
                return -_loglik(-np.expm1(-c * np.exp(b * (np.log(levels) - log_lod))), x, n)
            res = minimize_scalar(nll, bounds=_LOG_SLOPE_BOUNDS, method="bounded",
                                  options={"xatol": 1e-8})
            return self.loglik + min(res.fun, nll(math.log(self.slope))) - cut

        centre = math.log(self.lod(p))
        low = (math.exp(brentq(profile, _LOG_LOD_BOUNDS[0], centre, xtol=1e-6))
               if profile(_LOG_LOD_BOUNDS[0]) > 0 else 0.0)
        high = (math.exp(brentq(profile, centre, _LOG_LOD_BOUNDS[1], xtol=1e-6))
                if profile(_LOG_LOD_BOUNDS[1]) > 0 else math.inf)
        return low, high


def fit_curve(levels, positives, n):
    """Two-parameter fit (LOD50 and slope). n: replicates, one number or one
    per level."""
    n_given = n
    levels, x, n = _check_data(levels, positives, n)
    log_levels = np.log(levels)

    def nll(par):
        if not (_LOG_SLOPE_BOUNDS[0] <= par[1] <= _LOG_SLOPE_BOUNDS[1]
                and _LOG_LOD_BOUNDS[0] <= par[0] <= _LOG_LOD_BOUNDS[1]):
            return 1e12
        return -_loglik(-np.expm1(-_LN2 * np.exp(math.exp(par[1]) * (log_levels - par[0]))), x, n)

    best = None
    for start in ((math.log(50.0), 0.0), (math.log(150.0), 0.5), (math.log(20.0), -0.5)):
        res = minimize(nll, start, method="Nelder-Mead",
                       options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": 4000})
        if best is None or res.fun < best.fun:
            best = res
    ll_max = -best.fun
    return CurveFit(math.exp(best.x[0]), math.exp(best.x[1]), ll_max,
                    2 * (_saturated_loglik(x, n) - ll_max),
                    tuple(float(v) for v in levels), tuple(float(v) for v in x),
                    int(n_given) if np.ndim(n_given) == 0 else tuple(int(v) for v in n_given))


def slope_test(levels, positives, n, factor=1.0):
    """Likelihood-ratio p-value for slope = 1 (one-parameter model adequate)."""
    one = fit_recovery(levels, positives, n, factor)
    two = fit_curve(levels, positives, n)
    return float(chi2.sf(max(0.0, 2 * (two.loglik - one.loglik)), 1))


def goodness_of_fit(fit, n_boot=2000, seed=20131):
    """Parametric-bootstrap p-value of the residual deviance of a CurveFit
    (each simulated data set is refitted)."""
    rng = np.random.default_rng(seed)
    levels = np.asarray(fit.levels)
    n = np.broadcast_to(np.asarray(fit.n), levels.shape)
    prob = fit.pod(levels)
    exceed = total = 0
    for _ in range(n_boot):
        xs = rng.binomial(n, prob)
        if xs.sum() == 0 or np.all(xs == n):
            continue
        total += 1
        exceed += fit_curve(levels, xs, fit.n).deviance >= fit.deviance - 1e-9
    return exceed / total


# ------------------------------------------------------------ published data
@lru_cache(maxsize=None)
def fitted(species, matrix, variant):
    """Two-parameter curve fitted to the published spiked samples (Table 3)."""
    key = (species, matrix, variant)
    if key not in vd.POSITIVE_PERCENT:
        raise KeyError(f"no validation data for {key}")
    return fit_curve(vd.LEVELS, vd.positives(key), vd.N_REPLICATES)


@lru_cache(maxsize=None)
def fitted_recovery(species, matrix, variant):
    """One-parameter fit to the published spiked samples, relative to the
    nominal factor of the variant."""
    key = (species, matrix, variant)
    if key not in vd.POSITIVE_PERCENT:
        raise KeyError(f"no validation data for {key}")
    return fit_recovery(vd.LEVELS, vd.positives(key), vd.N_REPLICATES,
                        RAYNAUD_FACTORS[variant])


@lru_cache(maxsize=None)
def fitted_limits(species, matrix, variant, conf=0.95):
    """LOD50 and LOD95 with profile-likelihood intervals for a validated
    combination: {'lod50': (estimate, low, high), 'lod95': (...)}."""
    fit = fitted(species, matrix, variant)
    return {name: (fit.lod(p),) + fit.lod_ci(p, conf)
            for name, p in (("lod50", 0.5), ("lod95", 0.95))}
