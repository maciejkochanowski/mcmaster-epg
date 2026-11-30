"""Herd-level results from one McMaster count per animal.

Three questions are answered:

* What fraction of the animals has a true EPG of at least t (for example a
  treatment threshold)?  `fraction_above` gives bounds that do not assume
  any distribution of EPG among the animals. They use only that the
  probability of a count of at least c rises with the true EPG, with the
  count model of the method profile (`profile.MethodProfile`: built in,
  entered by hand or calibrated from one's own spiked samples).
* What is the mean EPG of the herd?  `herd_mean` corrects the mean count
  for egg loss and gives a negative binomial profile-likelihood interval.
* How many animals must be examined to find at least one positive?
  `animals_needed`.

Under the usual negative binomial (gamma) model of parasite aggregation,
`aggregated_estimates` gives narrower intervals for the fraction above a
threshold and an estimate of prevalence; it depends on that model. In small
herds its likelihood-ratio cutoffs are calibrated by a parametric bootstrap,
and a goodness-of-fit test with a check against the assumption-free limits
reports when the model does not describe the counts.

The fraction of infected animals (any EPG above 0) has no upper bound: an
animal with a very low EPG is almost always negative, so no number of
negative results excludes that every animal is infected. Without
assumptions only its lower bound (the positives) is available; the
aggregation model gives an estimate whose upper limit is often 100%.

Assumptions: one examination per animal, examinations independent, no false
positives (eggs are identified correctly), and the animals behave like the
spiked samples behind the method profile.

Uncertainty. Intervals combine sampling error of the herd data and the
uncertainty of recovery and dispersion stored in the profile (percentiles),
splitting 1 - conf by Bonferroni,
so their coverage is at least conf. Supported conf: 0.90 and 0.95.
"""

import math

import numpy as np
from scipy.optimize import brentq, linprog, minimize, minimize_scalar
from scipy.special import expit, gammaincc, gammainccinv, gammaln, logit, roots_genlaguerre
from scipy.stats import beta, chi2, nbinom, poisson

from .profile import builtin_profile

#: tail probability at the threshold that defines the second event used for
#: the lower bound: the smallest count c >= 2 with P(count >= c | t) <= this.
HIGH_COUNT_TAIL = 0.05

_SUPPORTED_CONF = (0.90, 0.95)
_K_BOUNDS = (math.log(1e-4), math.log(1e5))


def count_model(variant, species=None, matrix="dog"):
    """Method profile of a validated built-in combination, or the nominal
    method (recovery 1, Poisson) when `species` is None. Every function of
    this module accepts any `profile.MethodProfile` as `model`."""
    return builtin_profile(variant, species, matrix, strict=True)


def _counts(counts):
    counts = np.asarray(counts)
    if counts.ndim != 1 or counts.size == 0:
        raise ValueError("give one count per animal")
    if np.any(counts < 0) or np.any(counts != np.round(counts)):
        raise ValueError("counts must be non-negative integers")
    return counts.astype(int)


def _check_conf(conf):
    if not any(math.isclose(conf, c) for c in _SUPPORTED_CONF):
        raise ValueError(f"conf must be one of {_SUPPORTED_CONF}")


def clopper_pearson(x, n, conf=0.95):
    """Exact two-sided binomial interval."""
    a = 1 - conf
    low = 0.0 if x == 0 else float(beta.ppf(a / 2, x, n - x + 1))
    high = 1.0 if x == n else float(beta.ppf(1 - a / 2, x + 1, n - x))
    return low, high


def _alpha_split(model, conf):
    """(level of each sampling interval, level of each parameter range)."""
    a = 1 - conf
    if not model.has_ranges:
        return 1 - a / 2, None          # two events share the whole alpha
    return 1 - a / 4, 1 - a / 4         # half to sampling, half to parameters


def high_count(model, threshold, conf=0.95):
    """Smallest c >= 2 with P(count >= c | threshold) <= HIGH_COUNT_TAIL at
    every parameter value (the count that animals under the threshold
    rarely reach)."""
    _, p_level = _alpha_split(model, conf)
    for c in range(2, 100000):
        top = (model.tail_range(c, threshold, p_level)[1] if model.has_ranges
               else model.tail(c, threshold))
        if top <= HIGH_COUNT_TAIL:
            return c
    raise ValueError("threshold too high for this variant")


def events(model, threshold, conf=0.95):
    """Counts c whose herd frequencies P(count >= c) constrain the limits.
    Chosen from the design only (not from the data): 1, about half, one and
    two times the expected count at the threshold, and high_count."""
    m_t = model.recovery * threshold / model.factor
    cs = {1, high_count(model, threshold, conf)}
    cs |= {max(2, round(m_t * f)) for f in (0.5, 1.0, 2.0)}
    return sorted(cs)


def _grid(threshold):
    return np.unique(np.concatenate([[0.0], np.geomspace(0.5, 1e5, 600),
                                     [threshold * (1 - 1e-9), threshold]]))


def _tail_matrix(model, grid, cs, r, k):
    mu = r * grid / model.factor
    c = np.asarray(cs)[:, None] - 1
    if math.isinf(k):
        return poisson.sf(c, mu)
    return nbinom.sf(c, k, k / (k + mu))


def _lp_limits(model, threshold, cs, q_lo, q_hi, r, k, grid=None):
    """Smallest and largest fraction at or above the threshold over all
    distributions of true EPG (supported on `grid`) whose P(count >= c) lies
    in [q_lo, q_hi] for every c in cs. None when no distribution fits."""
    grid = _grid(threshold) if grid is None else np.unique(np.concatenate([grid, _grid(threshold)]))
    tails = _tail_matrix(model, grid, cs, r, k)
    above = (grid >= threshold).astype(float)
    kw = dict(A_ub=np.vstack([tails, -tails]),
              b_ub=np.concatenate([np.asarray(q_hi) + 1e-7, -(np.asarray(q_lo) - 1e-7)]),
              A_eq=np.ones((1, grid.size)), b_eq=[1.0], bounds=(0, None), method="highs")
    low, high = linprog(above, **kw), linprog(-above, **kw)
    if low.status != 0 or high.status != 0:
        return None
    return max(0.0, low.fun), min(1.0, -high.fun)


def _k_grid(model, level):
    (_, _), (k_lo, k_hi) = model.ranges(level)
    return sorted({k_lo, model.k, k_hi}, key=lambda v: (math.isinf(v), v))


def fraction_above(counts, threshold, model, conf=0.95):
    """Limits for the fraction of animals with true EPG >= threshold that
    hold for every distribution of EPG among the animals.

    The herd frequencies q_c = P(count >= c) for the counts c of `events`
    get exact binomial intervals (Bonferroni); a linear programme then finds
    the smallest and largest fraction at or above the threshold over all
    distributions of true EPG whose q_c lie in those intervals. A larger
    recovery shifts both limits down (it rescales the EPG axis), so the
    lower limit is taken at the upper end of the recovery range and the
    upper limit at the lower end; k is varied over its range and estimate.
    """
    _check_conf(conf)
    y = _counts(counts)
    if threshold <= 0:
        raise ValueError("threshold must be positive")
    n = y.size
    s_level, p_level = _alpha_split(model, conf)
    cs = events(model, threshold, conf)
    x = np.array([(y >= c).sum() for c in cs])
    a_each = (1 - s_level) * 2 / len(cs)       # alpha of the sampling share, split over cs
    bands = [clopper_pearson(int(v), n, 1 - a_each) for v in x]
    q_lo, q_hi = np.array([b[0] for b in bands]), np.array([b[1] for b in bands])
    if model.has_ranges:
        (r_lo, r_hi), _ = model.ranges(p_level)
        ks = _k_grid(model, p_level)
    else:
        r_lo = r_hi = model.recovery
        ks = [model.k]
    lows = [v[0] for v in (_lp_limits(model, threshold, cs, q_lo, q_hi, r_hi, k) for k in ks) if v]
    highs = [v[1] for v in (_lp_limits(model, threshold, cs, q_lo, q_hi, r_lo, k) for k in ks) if v]
    consistent = bool(lows and highs)
    q = x / n
    ident = _lp_limits(model, threshold, cs, q, q, model.recovery, model.k)
    return {
        "threshold": threshold,
        "lower": min(lows) if lows else 0.0,
        "upper": max(highs) if highs else 1.0,
        # limits with the observed frequencies taken as exact and the
        # parameters at their estimates (no sampling error); None if the
        # observed frequencies fit no distribution exactly
        "identified": ident,
        # False when no distribution fits the counts even allowing for
        # sampling error: the herd does not behave like the spiked samples
        "consistent": consistent,
        "detection_at_threshold": model.tail(1, threshold),
        "detection_range": (model.tail_range(1, threshold, p_level) if model.has_ranges
                            else (model.tail(1, threshold),) * 2),
        "extrapolated": model.extrapolated(threshold),
        "events": [{"count_at_least": int(c), "animals": int(v)} for c, v in zip(cs, x)],
        "conf": conf,
    }


# --------------------------------------------------------------- mean EPG
def _nb_loglik(y, m, k):
    if m == 0:
        return 0.0 if not y.any() else -math.inf
    if math.isinf(k):
        return float(poisson.logpmf(y, m).sum())
    return float((gammaln(y + k) - gammaln(k) - gammaln(y + 1)
                  + k * math.log(k / (k + m)) + y * math.log(m / (k + m))).sum())


def _profile(y, m):
    """Log-likelihood maximised over k (Poisson included as k = inf)."""
    res = minimize_scalar(lambda t: -_nb_loglik(y, m, math.exp(t)), bounds=_K_BOUNDS,
                          method="bounded", options={"xatol": 1e-8})
    return max(-res.fun, _nb_loglik(y, m, math.inf)), math.exp(res.x)


def mean_count_interval(counts, conf=0.95):
    """Mean count per animal, its profile-likelihood interval under a
    negative binomial distribution between animals, and the estimated k."""
    y = _counts(counts)
    m = float(y.mean())
    ll_max, k_hat = _profile(y, m)
    if _nb_loglik(y, m, math.inf) >= ll_max - 1e-9:
        k_hat = math.inf
    if m == 0:
        return m, (0.0, math.inf), k_hat
    cut = chi2.ppf(conf, 1) / 2

    def g(mu):
        return _profile(y, mu)[0] - (ll_max - cut)

    low = brentq(g, m * 1e-9, m, xtol=1e-10 * m)
    high, top = math.inf, m * 2
    while top < m * 1e8:
        if g(top) < 0:
            high = brentq(g, m, top, xtol=1e-8 * m)
            break
        top *= 4
    return m, (low, high), k_hat


def herd_mean(counts, model, conf=0.95):
    """Mean EPG of the herd corrected for egg loss: mean count * factor /
    recovery. The interval combines the profile-likelihood interval of the
    mean count (level 1 - alpha/2) and the bootstrap range of recovery
    (level 1 - alpha/2)."""
    _check_conf(conf)
    a = 1 - conf
    if not model.has_ranges:
        m, (lo, hi), k = mean_count_interval(counts, conf)
        return {"mean_epg": m * model.factor, "ci": (lo * model.factor, hi * model.factor),
                "factor": model.factor, "aggregation_k": k, "conf": conf}
    m, (lo, hi), k = mean_count_interval(counts, 1 - a / 2)
    (r_lo, r_hi), _ = model.ranges(1 - a / 2)
    f = model.factor / model.recovery
    return {"mean_epg": m * f, "ci": (lo * model.factor / r_hi, hi * model.factor / r_lo),
            "factor": f, "aggregation_k": k, "conf": conf}


# --------------------------------------------------------------- aggregation model
# The usual model of parasite aggregation: a fraction `prevalence` of the
# animals is infected and their true EPG follows a gamma distribution with
# shape a (a < 1: strong aggregation) and mean mu; the others shed no eggs.
# Counts then follow the count model of the combination. This narrows the
# limits of `fraction_above` at the price of the gamma assumption.

_NODES = 40
#: herds with fewer animals get bootstrap-calibrated intervals by default
CALIBRATE_BELOW = 60
#: significance level of the model check
CHECK_ALPHA = 0.05
#: lower edges of the count classes of the goodness-of-fit test
GOF_EDGES = (0, 1, 2, 4, 8, 16, 32, 64)
_A_BOUNDS = (math.log(0.02), math.log(50.0))
_MU_BOUNDS = (math.log(1e-2), math.log(1e6))
_Z_BOUNDS = (-12.0, 12.0)


def _nb_pmf(y, a, m):
    """Negative binomial pmf with shape a and mean m > 0 (the same values as
    scipy.stats.nbinom.pmf(y, a, a / (a + m)), without its overhead)."""
    return np.exp(gammaln(y + a) - gammaln(a) - gammaln(y + 1)
                  - a * np.log1p(m / a) + y * (np.log(m) - np.log(a + m)))


def _within(k):
    """Gauss quadrature for the within-sample gamma factor G (mean 1,
    shape k) of the negative binomial count model."""
    if math.isinf(k) or k > 1e4:
        return np.ones(1), np.ones(1)
    x, w = roots_genlaguerre(_NODES, k - 1)
    return x / k, w / w.sum()


class _Aggregated:
    def __init__(self, counts, model, r, k):
        y = _counts(counts)
        self.values, self.freq = np.unique(y, return_counts=True)
        self.scale = r / model.factor
        self.g, self.gw = _within(k)
        # optimiser tolerances; looser in the bootstrap herds (coarse=True),
        # where the statistics are needed to about 1e-3
        self.coarse = False

    def _opts(self, fine):
        if self.coarse:
            return {"xatol": 1e-4, "fatol": 1e-5, "maxiter": 800}
        return fine

    def infected_pmf(self, a, mu):
        m = self.scale * mu * self.g[None, :]
        return _nb_pmf(self.values[:, None], a, m) @ self.gw

    def loglik(self, prevalence, a, mu):
        f = prevalence * self.infected_pmf(a, mu)
        f = f + (1 - prevalence) * (self.values == 0)
        return float((self.freq * np.log(np.clip(f, 1e-300, None))).sum())

    def pmf(self, values, prevalence, a, mu):
        """P(count = v) for the counts `values` under the model."""
        values = np.asarray(values)
        m = self.scale * mu * self.g[None, :]
        p = _nb_pmf(values[:, None], a, m) @ self.gw
        return prevalence * p + (1 - prevalence) * (values == 0)

    def fit(self, start=None):
        """Maximum likelihood (prevalence, shape, mean, log-likelihood).
        `start` (prevalence, shape, mean) replaces the first default start."""
        def nll(v):
            z, la, lmu = v
            if not (_Z_BOUNDS[0] <= z <= _Z_BOUNDS[1] and _A_BOUNDS[0] <= la <= _A_BOUNDS[1]
                    and _MU_BOUNDS[0] <= lmu <= _MU_BOUNDS[1]):
                return 1e12
            return -self.loglik(expit(z), math.exp(la), math.exp(lmu))
        mean = max(float((self.values * self.freq).sum() / self.freq.sum()), 0.05)
        inits = []
        for p0, a0 in ((0.5, 1.0), (0.95, 0.3), (0.5, 3.0)):
            inits.append((math.log(p0 / (1 - p0)), math.log(a0), math.log(mean / (p0 * self.scale))))
        if start is not None:
            p0, a0, mu0 = start
            z0 = float(np.clip(logit(min(max(p0, 1e-6), 1 - 1e-6)), *_Z_BOUNDS))
            inits = [(z0, math.log(a0), math.log(mu0)), inits[0]]
        best = None
        for x0 in inits:
            res = minimize(nll, x0, method="Nelder-Mead",
                           options=self._opts({"xatol": 1e-6, "fatol": 1e-8, "maxiter": 3000}))
            if best is None or res.fun < best.fun:
                best = res
        res = minimize(nll, best.x, method="Nelder-Mead",
                       options=self._opts({"xatol": 1e-8, "fatol": 1e-10, "maxiter": 3000}))
        if res.fun < best.fun:
            best = res
        z, la, lmu = best.x
        return expit(z), math.exp(la), math.exp(lmu), -best.fun

    def profile(self, value, quantity, threshold, start):
        """Log-likelihood maximised with prevalence or the fraction above the
        threshold fixed at `value`. `start` holds (log shape, log mean)
        starting points; the first is replaced by the optimum (warm start).

        With the fraction above fixed at f, the free parameters are the
        shape a and w, prevalence = f + (1 - f) expit(w); the mean then
        follows from P(EPG >= t | infected) = f / prevalence. Every point
        of this parametrisation is a valid model, so the search can start
        anywhere (a search over (a, mean) has no valid model wherever
        P(EPG >= t | infected) < f, which includes the maximum-likelihood
        point when f is above the estimate)."""
        if quantity == "prevalence":
            def nll(v):
                la, lmu = v
                if not (_A_BOUNDS[0] <= la <= _A_BOUNDS[1] and _MU_BOUNDS[0] <= lmu <= _MU_BOUNDS[1]):
                    return 1e12
                return -self.loglik(value, math.exp(la), math.exp(lmu))
            best = None
            for st in start:
                res = minimize(nll, st, method="Nelder-Mead",
                               options=self._opts({"xatol": 1e-5, "fatol": 1e-7, "maxiter": 1500}))
                if best is None or res.fun < best.fun:
                    best = res
            start[0] = tuple(best.x)        # warm start for the next value
            return -best.fun

        f = value

        def unpack(v):
            la, w = v
            a = math.exp(la)
            prev = f + (1 - f) * float(expit(w))
            x = float(gammainccinv(a, f / prev))
            return a, prev, (a * threshold / x if x > 0 else math.inf)

        def nll(v):
            if not (_A_BOUNDS[0] <= v[0] <= _A_BOUNDS[1] and _Z_BOUNDS[0] <= v[1] <= _Z_BOUNDS[1]):
                return 1e12
            a, prev, mu = unpack(v)
            # mu is 0 when the fixed fraction is 0 (gammainccinv gives inf)
            if not (math.isfinite(mu) and mu > 0 and _MU_BOUNDS[0] <= math.log(mu) <= _MU_BOUNDS[1]):
                return 1e12
            return -self.loglik(prev, a, mu)

        def to_w(la, lmu):
            a, mu = math.exp(la), math.exp(lmu)
            sf = float(gammaincc(a, a * threshold / mu))
            prev = f / sf if sf > f else 1.0
            u = (prev - f) / (1 - f) if f < 1 else 0.5
            return float(np.clip(logit(min(max(u, 1e-5), 1 - 1e-5)), -11.5, 11.5))

        inits = []
        for la, lmu in start:
            la = float(np.clip(la, _A_BOUNDS[0] + 1e-3, _A_BOUNDS[1] - 1e-3))
            x0 = (la, to_w(la, lmu))
            if x0 not in inits:
                inits.append(x0)
        # if no start gives a model with the mean inside its bounds (a small
        # shape with a large fixed fraction needs a huge mean), shapes that do
        extra = [(inits[0][0], 0.0), (0.0, 0.0), (math.log(3.0), 0.0)]
        best = None
        for x0 in inits + extra:
            if best is not None and best.fun < 1e11 and x0 in extra:
                break
            res = minimize(nll, x0, method="Nelder-Mead",
                           options=self._opts({"xatol": 1e-5, "fatol": 1e-7, "maxiter": 1500}))
            if best is None or res.fun < best.fun:
                best = res
        if best.fun < 1e11:             # warm start for the next value, as (log a, log mu)
            a, _, mu = unpack(best.x)
            if math.isfinite(mu) and mu > 0:
                start[0] = (math.log(a), math.log(mu))
        return -best.fun


def _profile_limit(agg, fit, quantity, threshold, cut, side):
    """Lower or upper profile-likelihood limit of prevalence or of the
    fraction above `threshold`: the value between the estimate and the edge
    of (0, 1) where the profile log-likelihood falls to ll_max - cut, or the
    boundary (0 or 1) when the profile is still above that at the edge.

    `agg.profile` is a numerical maximum that warm-starts from the result of
    its previous call, so two evaluations at the same value can differ. The
    function is therefore memoised within the call (brentq sees exactly the
    values the checks saw), the edge gets a second, warm-started evaluation
    and keeps the higher log-likelihood, and the end at the estimate is
    positive by construction. A repeated evaluation can no longer put both
    ends of the bracket above the cutoff."""
    prev, a, mu, ll_max = fit
    est = float(prev if quantity == "prevalence" else prev * gammaincc(a, a * threshold / mu))
    starts = [(math.log(a), math.log(mu)), (math.log(a), math.log(mu))]
    base = ll_max - cut
    lower = side == "lower"
    edge, boundary = (1e-6, 0.0) if lower else (1 - 1e-6, 1.0)
    if not (est > edge if lower else est < edge):     # also when est is not finite
        return boundary
    values = {}

    def g(v):
        if v not in values:
            values[v] = agg.profile(v, quantity, threshold, starts) - base
        return values[v]

    # A maximum can only be improved by a second run from the first one's
    # optimum, so the edge keeps the higher value. When the first run is
    # already above the cutoff the higher one is too, and the boundary
    # follows without a second run.
    f_edge = g(edge)
    if f_edge <= 0:
        again = agg.profile(edge, quantity, threshold, starts) - base
        if again > f_edge:
            values[edge] = f_edge = again
    if not f_edge <= 0:          # above the cutoff at the edge (or not finite)
        return boundary
    # At the estimate the profile is at least ll_max (the maximum-likelihood
    # (a, mu) is one of the starts), so g(est) >= cut > 0. The evaluation is
    # kept for the warm start of the search; its value is raised to cut if
    # needed, so that the sign change does not depend on the optimiser.
    if not g(est) >= cut:
        values[est] = cut
    # g(edge) <= 0 < cut <= g(est): brentq always gets a sign change
    return brentq(g, edge, est, xtol=1e-4) if lower else brentq(g, est, edge, xtol=1e-4)


def _simulate(rng, n, fit, model):
    """Counts of n animals drawn from the fitted aggregation model with the
    count model at its estimates."""
    prev, a, mu, _ = fit
    lam = np.where(rng.random(n) < prev, rng.gamma(a, mu / a, n), 0.0)
    m = model.recovery * lam / model.factor
    if not (math.isinf(model.k) or model.k > 1e4):
        m = m * rng.gamma(model.k, 1 / model.k, n)
    return rng.poisson(m)


def _gof_stat(agg, fit, y):
    """Deviance G2 of the counts in the classes GOF_EDGES against the
    fitted model."""
    prev, a, mu, _ = fit
    top = GOF_EDGES[-1]
    p = agg.pmf(np.arange(top), prev, a, mu)
    probs = [p[lo:hi].sum() for lo, hi in zip(GOF_EDGES[:-1], GOF_EDGES[1:])]
    probs.append(max(0.0, 1.0 - p.sum()))
    obs = np.array([((y >= lo) & (y < hi)).sum() for lo, hi in
                    zip(GOF_EDGES, list(GOF_EDGES[1:]) + [math.inf])], float)
    exp_ = np.clip(np.array(probs) * y.size, 1e-12, None)
    pos = obs > 0
    return float(2 * (obs[pos] * np.log(obs[pos] / exp_[pos])).sum())


def _quantity_value(fit, quantity, t):
    prev, a, mu, _ = fit
    return float(prev if quantity == "prevalence" else prev * gammaincc(a, a * t / mu))


def _bootstrap(y, model, fit, quantities, n_boot, seed):
    """Parametric bootstrap from the fitted aggregation model (recovery and
    k at their estimates). For every replicate: the likelihood-ratio
    statistic 2 (max log-likelihood - profile log-likelihood at the value of
    each quantity in the generating model) and the goodness-of-fit deviance."""
    rng = np.random.default_rng(seed)
    prev, a, mu, _ = fit
    truth = [_quantity_value(fit, q, t) for q, t in quantities]
    stats = np.full((n_boot, len(quantities)), np.nan)
    gof = np.full(n_boot, np.nan)
    for b in range(n_boot):
        yb = _simulate(rng, y.size, fit, model)
        agg = _Aggregated(yb, model, model.recovery, model.k)
        agg.coarse = True
        fb = agg.fit(start=(prev, a, mu))
        gof[b] = _gof_stat(agg, fb, yb)
        for j, ((q, t), v) in enumerate(zip(quantities, truth)):
            if not 0 < v < 1:
                continue
            starts = [(math.log(fb[1]), math.log(fb[2])), (math.log(a), math.log(mu))]
            ll_p = agg.profile(v, q, t, starts)
            if ll_p > -1e11:
                stats[b, j] = 2 * max(0.0, max(fb[3], ll_p) - ll_p)
    return stats, gof


def aggregated_estimates(counts, model, thresholds=(), conf=0.95, calibrate=None,
                         n_boot=200, seed=0, check=True, free=None):
    """Prevalence and fractions at or above thresholds under the gamma
    aggregation model, with profile-likelihood intervals. As in
    `fraction_above`, the lower limits use the upper end of the recovery
    range and the upper limits its lower end, over the range of k; half of
    1 - conf goes to the herd data, half to the parameters.

    calibrate: replace the chi-square cutoff of each interval by the same
    quantile of the likelihood-ratio statistic in `n_boot` parametric
    bootstrap herds from the fitted model (never below the chi-square
    cutoff). None: only for herds of fewer than CALIBRATE_BELOW animals.
    check: model check (`model_check` in the result): a goodness-of-fit test
    of the counts in classes 0, 1, 2-3, 4-7, ... (deviance, bootstrap
    p-value from the same herds) and whether each estimate lies within the
    assumption-free limits of `fraction_above` (`free`: those results, if
    already computed). The bootstrap uses `seed`, so results are repeatable."""
    _check_conf(conf)
    s_level, p_level = _alpha_split(model, conf)
    level = 2 * s_level - 1 if model.has_ranges else conf
    cut = chi2.ppf(level, 1) / 2
    if model.has_ranges:
        (r_lo, r_hi), _ = model.ranges(p_level)
        ks = _k_grid(model, p_level)
    else:
        r_lo = r_hi = model.recovery
        ks = [model.k]
    y = _counts(counts)
    if calibrate is None:
        calibrate = y.size < CALIBRATE_BELOW
    point = _Aggregated(y, model, model.recovery, model.k)
    prev, a, mu, _ = fit = point.fit()
    fits = {}
    for r in {r_lo, r_hi}:
        for k in ks:
            agg = _Aggregated(counts, model, r, k)
            fits[(r, k)] = (agg, agg.fit())
    out = {"prevalence": prev, "shape": a, "mean_infected_epg": mu, "conf": conf}

    quantities = [("prevalence", None)] + [("above", t) for t in thresholds]
    cuts = [cut] * len(quantities)
    gof_p = None
    if calibrate or check:
        stats, gof = _bootstrap(y, model, fit, quantities, n_boot, seed)
        if calibrate:
            for j in range(len(quantities)):
                col = stats[:, j][np.isfinite(stats[:, j])]
                if col.size:
                    cuts[j] = max(cut, float(np.quantile(col, level)) / 2)
        if check:
            obs = _gof_stat(point, fit, y)
            ok = gof[np.isfinite(gof)]
            gof_p = float((1 + (ok >= obs - 1e-9).sum()) / (ok.size + 1))
    out["calibration"] = {"calibrated": bool(calibrate), "n_boot": n_boot if calibrate else 0,
                          "seed": seed, "cut_asymptotic": cut,
                          "cut": {"prevalence": cuts[0],
                                  **{str(t): c for t, c in zip(thresholds, cuts[1:])}}}

    def limits_for(quantity, t, c):
        lo = min(_profile_limit(*fits[(r_hi, k)], quantity, t, c, "lower") for k in ks)
        hi = max(_profile_limit(*fits[(r_lo, k)], quantity, t, c, "upper") for k in ks)
        return lo, hi

    out["prevalence_ci"] = limits_for("prevalence", None, cuts[0])
    out["above"] = []
    for t, c in zip(thresholds, cuts[1:]):
        est = prev * float(gammaincc(a, a * t / mu))
        out["above"].append({"threshold": t, "estimate": est, "ci": limits_for("above", t, c)})
    if check:
        if free is None:
            free = [fraction_above(y, t, model, conf) for t in thresholds]
        inside = [f["lower"] - 1e-9 <= row["estimate"] <= f["upper"] + 1e-9
                  for f, row in zip(free, out["above"])]
        out["model_check"] = {
            "gof_p": gof_p, "alpha": CHECK_ALPHA, "classes": list(GOF_EDGES),
            "inside_free_limits": inside,
            "ok": bool(gof_p >= CHECK_ALPHA and all(inside)),
        }
    else:
        out["model_check"] = None
    return out


# --------------------------------------------------------------- planning
def animals_needed(prevalence, threshold, model, conf=0.95):
    """Animals to examine so that, if at least `prevalence` of the herd has
    a true EPG of at least `threshold`, one positive is found with
    probability `conf`. No distribution of EPG is assumed: each such animal
    is positive with probability at least P(count >= 1 | threshold), here
    taken at the least favourable end of the 95% parameter range."""
    if not 0 < prevalence <= 1:
        raise ValueError("prevalence must be in (0, 1]")
    if not 0 < conf < 1:
        raise ValueError("conf must be between 0 and 1")
    s = model.tail_range(1, threshold, 0.95)[0] if model.has_ranges else model.tail(1, threshold)
    p = prevalence * s
    if p >= 1:
        return 1, s
    return max(1, math.ceil(math.log(1 - conf) / math.log1p(-p) - 1e-12)), s


def summarise_herd(counts, variant=None, species=None, matrix="dog", thresholds=(), conf=0.95,
                   aggregation=True, profile=None, calibrate=None, n_boot=200, seed=0):
    """All herd-level results in one record, for a built-in combination
    (variant, species, matrix) or any `profile`. `aggregation=False` skips
    the gamma aggregation model (the slowest part); `calibrate`, `n_boot`
    and `seed` go to `aggregated_estimates`."""
    model = profile if profile is not None else count_model(variant, species, matrix)
    y = _counts(counts)
    x, n = int((y > 0).sum()), y.size
    above = [fraction_above(y, t, model, conf) for t in thresholds]
    return {
        "profile": model.name, "variant": model.variant, "species": model.species,
        "matrix": model.matrix, "parameter_uncertainty": model.has_ranges,
        "corrects_egg_loss": model.has_correction,
        "recovery": model.recovery, "dispersion_k": model.k,
        "animals": n, "positive": x, "apparent_prevalence": x / n,
        "apparent_prevalence_ci": clopper_pearson(x, n, conf),
        "mean": herd_mean(y, model, conf),
        "above": above,
        "aggregation": (aggregated_estimates(y, model, thresholds, conf, calibrate=calibrate,
                                             n_boot=n_boot, seed=seed, free=above)
                        if aggregation and x > 0 else None),
        "conf": conf,
    }
