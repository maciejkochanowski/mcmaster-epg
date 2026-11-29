"""Count model fitted to the published count summaries.

Counts in the counted area are modelled as negative binomial with mean
recovery * epg / factor and dispersion k (variance = mean + mean**2 / k;
k -> infinity is Poisson). The paper reports, for each level, the mean and
standard deviation of ln(count + 1) over 20 replicates (Tables 1 and 2);
recovery and k are estimated by least squares on those two summaries.
"""

from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.optimize import minimize
from scipy.stats import nbinom, poisson

from . import validation_data as vd
from .factors import RAYNAUD_FACTORS

K_POISSON = 1000.0  # search limit for k; a fit at this limit is reported as Poisson (k = inf)
_BOUNDS = ((-5.0, 2.5), (-3.0, math.log(K_POISSON)))


def ln_moments(mean_count, k=None):
    """Mean and SD of ln(count + 1), and P(count = 0), for each mean count."""
    mu = np.atleast_1d(np.asarray(mean_count, dtype=float))
    poisson_like = k is None or k >= K_POISSON
    spread = mu if poisson_like else mu + mu ** 2 / k
    top = int(min(20000, mu.max() + 12 * math.sqrt(spread.max()) + 30))
    c = np.arange(top + 1)[:, None]
    pmf = poisson.pmf(c, mu) if poisson_like else nbinom.pmf(c, k, k / (k + mu))
    lc = np.log1p(c)
    m = (pmf * lc).sum(axis=0)
    v = (pmf * lc ** 2).sum(axis=0) - m ** 2
    return m, np.sqrt(np.clip(v, 0, None)), pmf[0]


@dataclass(frozen=True)
class CountFit:
    recovery: float
    k: float
    factor: float
    rss: float

    @property
    def overdispersed(self):
        return math.isfinite(self.k)

    def mean_count(self, epg):
        return self.recovery * np.asarray(epg, dtype=float) / self.factor

    def pod(self, epg):
        mu = self.mean_count(epg)
        if not self.overdispersed:
            return -np.expm1(-mu)
        return -np.expm1(-self.k * np.log1p(mu / self.k))


def fit_count_model(levels, mean_ln, sd_ln, factor, start=None):
    levels = np.asarray(levels, dtype=float)
    mean_ln = np.asarray(mean_ln, dtype=float)
    sd_ln = np.asarray(sd_ln, dtype=float)
    if not (levels.shape == mean_ln.shape == sd_ln.shape) or levels.size < 2:
        raise ValueError("levels, mean_ln and sd_ln must have the same length (at least 2)")

    def rss(par):
        if not all(lo <= p <= hi for p, (lo, hi) in zip(par, _BOUNDS)):
            return 1e9
        m, s, _ = ln_moments(math.exp(par[0]) * levels / factor, math.exp(par[1]))
        return float(((m - mean_ln) ** 2 + (s - sd_ln) ** 2).sum())

    starts = [start] if start is not None else [(0.0, 0.0), (-1.0, 2.0), (0.0, 4.0), (-2.0, 1.0)]
    best = None
    for st in starts:
        res = minimize(rss, st, method="Nelder-Mead",
                       options={"xatol": 1e-6, "fatol": 1e-10, "maxiter": 2000})
        if best is None or res.fun < best.fun:
            best = res
    k = math.exp(best.x[1])
    if k >= 0.999 * K_POISSON:
        k = math.inf
    return CountFit(math.exp(best.x[0]), k, float(factor), float(best.fun))


def bootstrap_count_model(fit, levels, n, n_boot=300, seed=20132):
    """Parametric bootstrap of (recovery, k): simulate n replicates per level,
    summarise as in the paper and refit. Returns an array of shape (n_boot, 2)."""
    rng = np.random.default_rng(seed)
    levels = np.asarray(levels, dtype=float)
    mu = fit.mean_count(levels)
    out = np.empty((n_boot, 2))
    start = (math.log(fit.recovery), math.log(min(fit.k, K_POISSON)))
    for b in range(n_boot):
        if fit.overdispersed:
            x = rng.negative_binomial(fit.k, fit.k / (fit.k + mu), size=(n, levels.size))
        else:
            x = rng.poisson(mu, size=(n, levels.size))
        lx = np.log1p(x)
        f = fit_count_model(levels, lx.mean(axis=0), lx.std(axis=0, ddof=1), fit.factor, start)
        out[b] = f.recovery, f.k
    return out


@lru_cache(maxsize=None)
def fitted_counts(species, matrix, variant):
    """Count model for a validated combination (Tables 1 and 2)."""
    key = (species, matrix, variant)
    if key not in vd.COUNT_LN_MEAN:
        raise KeyError(f"no validation data for {key}")
    return fit_count_model(vd.LEVELS, vd.COUNT_LN_MEAN[key], vd.COUNT_LN_SD[key],
                           RAYNAUD_FACTORS[variant])
