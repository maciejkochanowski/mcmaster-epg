"""Count model fitted to per-level summaries of spiked samples.

Published spiking studies rarely give the individual counts. They give, for
each spiking level, the number of replicates n, the mean and the standard
deviation (or CV) of the counts or of the EPG, and sometimes the share of
positive replicates. This module fits the count model of the package to such
summaries:

    count ~ NB(mean = r * level / factor, variance = mean + mean**2 / k)

with an approximate likelihood built from the summaries:

* mean of the n counts: normal, variance (mu + mu**2 / k) / n;
* sample variance: gamma with mean sigma**2 and (n - 1) degrees of freedom
  (the normal-theory approximation; skipped when the SD is 0 or missing);
* positives: binomial(n, 1 - P_NB(0)).

The approximation is only used to find estimates. Intervals, the test of
proportionality and the predictions of the share of positives come from a
parametric bootstrap of the actual design (n negative-binomial counts per
level, summarised the same way and refitted), so they do not rest on the
approximation.
"""

from dataclasses import dataclass, field
import math

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.special import gammaln
from scipy.stats import nbinom, poisson

K_MAX = 1000.0
_LOGK = (math.log(1e-2), math.log(K_MAX))
COMPONENTS = ("mean", "sd", "pos")


def _p0(mu, k):
    return np.exp(-mu) if math.isinf(k) else (k / (k + mu)) ** k


def _loglik(mu, k, n, m, s, npos, use):
    var = mu + (0.0 if math.isinf(k) else mu ** 2 / k)
    ll = 0.0
    if "mean" in use:
        ok = ~np.isnan(m)
        v = var[ok] / n[ok]
        ll += float((-0.5 * np.log(2 * math.pi * v) - (m[ok] - mu[ok]) ** 2 / (2 * v)).sum())
    if "sd" in use:
        ok = ~np.isnan(s) & (s > 0) & (n > 1)
        if ok.any():
            df = n[ok] - 1
            shape, scale = df / 2, 2 * var[ok] / df
            x = s[ok] ** 2
            ll += float(((shape - 1) * np.log(x) - x / scale - gammaln(shape) - shape * np.log(scale)).sum())
    if "pos" in use:
        ok = ~np.isnan(npos)
        if ok.any():
            p = np.clip(1 - _p0(mu[ok], k), 1e-12, 1 - 1e-12)
            ll += float((npos[ok] * np.log(p) + (n[ok] - npos[ok]) * np.log1p(-p)).sum())
    return ll


@dataclass
class SummaryFit:
    recovery: float
    k: float
    slope: float
    loglik: float
    use: tuple
    boot: dict = field(default_factory=dict)

    def interval(self, name, conf=0.95):
        """Percentile interval from the bootstrap. For k the percentiles are
        taken of 1 / k (0 for Poisson), so that k = inf is handled."""
        x = np.asarray(self.boot.get(name, []), dtype=float)
        if x.size == 0:
            return (float("nan"), float("nan"))
        a = (1 - conf) / 2
        if name == "k":
            lo_a, hi_a = np.quantile(1.0 / x, [a, 1 - a])
            return (float(1.0 / hi_a) if hi_a > 0 else math.inf,
                    float(1.0 / lo_a) if lo_a > 0 else math.inf)
        return tuple(float(v) for v in np.quantile(x, [a, 1 - a]))


class Design:
    """Levels and summaries of one data set, on the count scale."""

    def __init__(self, level, n, mean, sd=None, pct_positive=None, factor=1.0):
        self.level = np.asarray(level, dtype=float)
        self.n = np.asarray(n, dtype=float)
        self.mean = np.asarray(mean, dtype=float)
        L = len(self.level)
        self.sd = np.full(L, np.nan) if sd is None else np.asarray(sd, dtype=float)
        pct = np.full(L, np.nan) if pct_positive is None else np.asarray(pct_positive, dtype=float)
        self.npos = np.round(pct / 100 * self.n)
        self.factor = float(factor)
        if not (len(self.n) == len(self.mean) == len(self.sd) == len(self.npos) == L):
            raise ValueError("all summaries need one value per level")

    def components(self):
        have = ["mean"]
        if np.any(~np.isnan(self.sd) & (self.sd > 0)):
            have.append("sd")
        if np.any(~np.isnan(self.npos)):
            have.append("pos")
        return tuple(have)


def fit(design, use=None, slope=False, start=None):
    """Maximum (approximate) likelihood estimates of recovery, k and, with
    slope=True, the exponent b in mean = exp(a) * (level / factor) ** b.
    `start` (a SummaryFit) gives a single starting point, used in the bootstrap."""
    use = tuple(use or design.components())
    x = design.level / design.factor
    est_k = "sd" in use or "pos" in use

    def unpack(par):
        a = par[0]
        lk = par[1] if est_k else _LOGK[1]
        b = par[-1] if slope else 1.0
        return a, lk, b

    def nll(par):
        a, lk, b = unpack(par)
        if not _LOGK[0] <= lk <= _LOGK[1] or not -5 < b < 5:
            return 1e300
        mu = np.exp(a) * x ** b
        k = math.exp(lk)
        k = math.inf if k >= 0.999 * K_MAX else k
        val = -_loglik(mu, k, design.n, design.mean, design.sd, design.npos, use)
        return val if np.isfinite(val) else 1e300

    ok = ~np.isnan(design.mean)
    a0 = math.log(max(design.mean[ok].sum(), 1e-3) / x[ok].sum())
    best = None
    if start is not None:
        k_s = math.log(min(start.k, 0.99 * K_MAX))
        starts = [[math.log(start.recovery)] + ([k_s] if est_k else []) + ([start.slope] if slope else [])]
    else:
        starts = [[a0] + ([k0] if est_k else []) + ([1.0] if slope else [])
                  for k0 in ((0.0, 2.5, -1.0, 6.5) if est_k else (None,))]
    for st in starts:
        res = minimize(nll, st, method="Nelder-Mead",
                       options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 6000})
        if best is None or res.fun < best.fun:
            best = res
    a, lk, b = unpack(best.x)
    k = math.exp(lk)
    k = math.inf if k >= 0.999 * K_MAX else k
    return SummaryFit(math.exp(a), k, float(b), -float(best.fun), use)


def simulate(design, recovery, k, rng):
    """One replicate of the design: per-level n counts, summarised."""
    mu = recovery * design.level / design.factor
    m, s, npos = [], [], []
    for mi, ni in zip(mu, design.n.astype(int)):
        y = rng.poisson(mi, ni) if math.isinf(k) else rng.negative_binomial(k, k / (k + mi), ni)
        m.append(y.mean())
        s.append(y.std(ddof=1) if ni > 1 else np.nan)
        npos.append((y > 0).sum())
    out = Design(design.level, design.n, m, s, None, design.factor)
    out.npos = np.asarray(npos, dtype=float)
    out.sd[np.isnan(design.sd)] = np.nan
    out.npos[np.isnan(design.npos)] = np.nan
    return out


def profile_loglik(design, recovery, use):
    """Approximate log likelihood maximised over k at a fixed recovery."""
    mu = recovery * design.level / design.factor

    def ll(lk):
        k = math.exp(lk)
        k = math.inf if k >= 0.999 * K_MAX else k
        v = _loglik(mu, k, design.n, design.mean, design.sd, design.npos, use)
        return v if np.isfinite(v) else -1e300

    if "sd" not in use and "pos" not in use:
        return ll(_LOGK[1])
    res = minimize_scalar(lambda lk: -ll(lk), bounds=_LOGK, method="bounded",
                          options={"xatol": 1e-7})
    return max(-float(res.fun), ll(_LOGK[1]))


def bootstrap(design, fitted, n_boot=500, seed=0):
    """Parametric bootstrap of recovery and k. Also stores, for every
    replicate, the likelihood-ratio statistic of the true (fitted) recovery,
    which calibrates the profile-likelihood interval (`calibrated_interval`)."""
    rng = np.random.default_rng(seed)
    r, k, lr = [], [], []
    for _ in range(n_boot):
        d = simulate(design, fitted.recovery, fitted.k, rng)
        f = fit(d, use=fitted.use, start=fitted)
        r.append(f.recovery)
        k.append(f.k)
        lr.append(max(0.0, 2 * (f.loglik - profile_loglik(d, fitted.recovery, fitted.use))))
    fitted.boot = {"recovery": r, "k": k, "lr_recovery": lr}
    return fitted


def calibrated_interval(design, fitted, conf=0.95):
    """Profile-likelihood interval for recovery whose cut-off is the `conf`
    quantile of the bootstrap likelihood-ratio statistic (instead of the
    chi-square quantile), as for the herd model of the package."""
    lr = fitted.boot.get("lr_recovery")
    cut = float(np.quantile(lr, conf)) if lr else 3.841
    top = fitted.loglik

    def g(log_r):
        return 2 * (top - profile_loglik(design, math.exp(log_r), fitted.use)) - cut

    centre = math.log(fitted.recovery)
    ends = []
    for step in (-0.05, 0.05):
        x = centre
        for _ in range(400):
            nxt = x + step
            if g(nxt) > 0:
                ends.append(math.exp(brentq(g, min(x, nxt), max(x, nxt), xtol=1e-6)))
                break
            x = nxt
        else:
            ends.append(0.0 if step < 0 else math.inf)
    return ends[0], ends[1], cut


def proportionality_test(design, n_boot=300, seed=1):
    """Likelihood-ratio test of b = 1 (constant recovery), p-value from a
    parametric bootstrap under the fitted proportional model."""
    null = fit(design)
    alt = fit(design, slope=True)
    lr = max(0.0, 2 * (alt.loglik - null.loglik))
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(n_boot):
        d = simulate(design, null.recovery, null.k, rng)
        f0 = fit(d, start=null)
        lr_b = max(0.0, 2 * (fit(d, slope=True, start=f0).loglik - f0.loglik))
        exceed += lr_b >= lr - 1e-9
    return {"slope": alt.slope, "lr": lr, "p": (exceed + 1) / (n_boot + 1)}


def predict_positives(design, n_boot=500, seed=2, conf=0.95):
    """Held-out check of the share of positives: fit recovery and k on the
    means and SDs only, then give the predictive interval of the number of
    positive replicates at each level (parameter uncertainty included by the
    bootstrap). Returns one dict per level with an observed share."""
    use = tuple(c for c in design.components() if c != "pos")
    if "sd" not in use:
        return []
    held = Design(design.level, design.n, design.mean, design.sd, None, design.factor)
    f = fit(held, use=use)
    rng = np.random.default_rng(seed)
    draws = np.empty((n_boot, len(design.level)))
    for b in range(n_boot):
        fb = fit(simulate(held, f.recovery, f.k, rng), use=use, start=f)
        mu = fb.recovery * design.level / design.factor
        p = 1 - _p0(mu, fb.k)
        draws[b] = rng.binomial(design.n.astype(int), p)
    a = (1 - conf) / 2
    lo, hi = np.quantile(draws, [a, 1 - a], axis=0)
    out = []
    for i in range(len(design.level)):
        if np.isnan(design.npos[i]):
            continue
        out.append({"level": float(design.level[i]), "n": int(design.n[i]),
                    "observed": int(design.npos[i]), "low": int(lo[i]), "high": int(hi[i]),
                    "inside": bool(lo[i] <= design.npos[i] <= hi[i])})
    return out
