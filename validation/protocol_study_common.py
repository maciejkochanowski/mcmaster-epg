"""Shared building blocks of the three studies of the sequential-protocol
intervals (run_protocol_chain_validation.py, run_protocol_p_validation.py,
run_protocol_interval_comparison.py). Not a script: imported by them.

Model. With lam the true EPG and theta = (rC, kC, rS, kS, p), the chamber
count is C ~ NB(rC lam / 15, kC), the grid count G | C ~ Bin(C, p) and the
slide count S ~ NB(rS lam / 7, kS), independent of (C, G); k = inf is
Poisson. The record is (1, G) if G >= 1, else (2, C) if C >= 1, else (3, S)
if S >= 1, else the negative record (0, 0).

Contents: environment helpers (`processes`, `scaled`), the truths of the
studies, exact enumeration of the records (`enumerate_records`, scipy.stats
pmfs only, independent of the package), three interval constructions for a
record (`interval_E` estimate-ordered exact, the construction of the package
with the per-tail level and the rectangle level as arguments; `interval_W`
Wilks profile likelihood; `lr_intervals` likelihood-ratio ordered exact),
the exact coverage of an interval table at one true EPG (`exact_cell`), the
fit of a simulated validation study (`fit_variant`), the profiles of a
study (`build_profiles`), and report helpers (`Numbers`, `Criterion`).

All functions are deterministic and defined at module level (picklable for
the process pools of the scripts).
"""

from __future__ import annotations

import math
import os
from pathlib import Path
import sys
import warnings

# one BLAS thread per process (the pools provide the parallelism); set before
# numpy is imported, so that the workers inherit it
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import gammaln  # noqa: E402
from scipy.stats import nbinom, poisson  # noqa: E402

_SRC = str(Path(__file__).resolve().parents[1] / "src")
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

from mcmaster_epg import SequentialProtocol  # noqa: E402
from mcmaster_epg import protocol as P  # noqa: E402
from mcmaster_epg import validation_data as vd  # noqa: E402
from mcmaster_epg.counts import K_POISSON, fit_count_model  # noqa: E402
from mcmaster_epg.profile import MethodProfile  # noqa: E402

# ---------------------------------------------------------------- environment
# SIM_SCALE multiplies the numbers of simulated replicates (every number at
# least 1), e.g. 4 on a cluster node or 0.05 for a quick smoke run
SCALE = float(os.environ.get("SIM_SCALE", 1))


def scaled(base):
    """max(1, round(base * SIM_SCALE))."""
    return max(1, round(base * SCALE))


def processes():
    """Worker processes: WORKERS, else the CPUs of the Slurm job, else the
    CPUs available here (at most 8, so that a laptop or login node stays
    usable), else 2."""
    if os.environ.get("WORKERS"):
        return max(1, int(os.environ["WORKERS"]))
    if os.environ.get("SLURM_CPUS_PER_TASK"):
        return max(1, int(os.environ["SLURM_CPUS_PER_TASK"]))
    try:
        n = len(os.sched_getaffinity(0))
    except AttributeError:          # not available on Windows and macOS
        n = os.cpu_count()
    return min(n, 8) if n else 2


def report_path(default, variable):
    """Path of a report: `default` unless the environment variable names
    another file."""
    if os.environ.get(variable):
        return Path(os.environ[variable])
    return Path(default)


def write_report(out, lines):
    """Write the report (UTF-8, LF), creating the parent directory."""
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


# ---------------------------------------------------------------- constants
LEVELS = vd.LEVELS
N_REPLICATES = vd.N_REPLICATES
FACTORS = (50.0, 15.0, 7.0)
F1, F2, F3 = FACTORS
P_CAP = P._P_CAP
VARIANTS = ("two_grids", "whole_chamber", "flotation_slide")
VARIANT_FACTORS = dict(zip(VARIANTS, FACTORS))
#: (report name, species, matrix) of the four built-in combinations
COMBOS = (("T. canis, dog", "toxocara_canis", "dog"),
          ("Trichuris, dog", "trichuris", "dog"),
          ("A. suum, dog", "ascaris_suum", "dog"),
          ("A. suum, pig", "ascaris_suum", "pig"))
#: (report name, theta) of the two stress truths of the chain study
STRESS = (("stress overdispersed", (0.5, 1.0, 0.15, 1.0, 0.35)),
          ("stress Poisson", (1.0, math.inf, 0.5, math.inf, 0.30)))
#: the twelve standard records (stage, count); (0, 0) is the negative record
STANDARD = ((0, 0), (1, 1), (1, 3), (1, 10), (2, 1), (2, 3), (2, 5), (2, 9), (2, 12),
            (2, 20), (3, 1), (3, 3))
STAGE_NAMES = {0: "negative", 1: "stage 1", 2: "stage 2", 3: "stage 3"}
#: relative tolerance of the comparisons with the package
REL = 1e-9

_PROTOCOLS = {}


def builtin_protocol(species, matrix):
    """`SequentialProtocol(species=species, matrix=matrix)`, cached per process
    (species None: the nominal protocol)."""
    key = (species, matrix)
    if key not in _PROTOCOLS:
        _PROTOCOLS[key] = SequentialProtocol(species=species, matrix=matrix)
    return _PROTOCOLS[key]


def without_ranges(protocol, p=None):
    """The protocol with the percentiles removed from its profiles (same point
    parameters); `p` None keeps a derived p, otherwise p is explicit."""
    from dataclasses import replace
    profiles = [replace(q, percentiles=(), recovery_q=(), k_q=()) for q in protocol.profiles]
    return SequentialProtocol(profiles, p=p)


def point_theta(species, matrix):
    """(rC, kC, rS, kS, p) at the point values of the built-in protocol."""
    prot = builtin_protocol(species, matrix)
    chamber, slide = prot.profiles[1], prot.profiles[2]
    return (float(chamber.recovery), float(chamber.k), float(slide.recovery), float(slide.k),
            float(prot.p))


theta_nominal = point_theta(None, "dog")


def truth_protocol(theta):
    """Protocol with known parameters theta = (rC, kC, rS, kS, p): three
    profiles without ranges (grid recovery p rC f1 / f2, k = kC) and an
    explicit p, so that its point theta is theta."""
    r_c, k_c, r_s, k_s, p = theta
    profiles = [MethodProfile(factor=F1, recovery=p * r_c * F1 / F2, k=k_c, variant=VARIANTS[0]),
                MethodProfile(factor=F2, recovery=r_c, k=k_c, variant=VARIANTS[1]),
                MethodProfile(factor=F3, recovery=r_s, k=k_s, variant=VARIANTS[2])]
    return SequentialProtocol(profiles, p=p)


def corner_truths(protocol, level):
    """Corner truths K1 low, K2 high, K3 p low, K4 p high of a protocol with
    ranges at the rectangle level `level`, each (rC, kC, rS, kS, p) with
    p = min((f2 / f1) rG / rC, 1 - 1e-9)."""
    profiles = protocol.profiles
    (g_lo, g_hi), _ = profiles[0].ranges(level)
    (c_lo, c_hi), (kc_lo, kc_hi) = profiles[1].ranges(level)
    (s_lo, s_hi), (ks_lo, ks_hi) = profiles[2].ranges(level)
    rows = ((g_lo, c_lo, kc_lo, s_lo, ks_lo),
            (g_hi, c_hi, kc_hi, s_hi, ks_hi),
            (g_lo, c_hi, kc_lo, s_lo, ks_lo),
            (g_hi, c_lo, kc_lo, s_hi, ks_lo))
    return [(float(r_c), float(k_c), float(r_s), float(k_s), min((F2 / F1) * r_g / r_c, P_CAP))
            for r_g, r_c, k_c, r_s, k_s in rows]


CORNER_NAMES = ("K1 low", "K2 high", "K3 p low", "K4 p high")


# ---------------------------------------------------------------- draws
def draw_nb(rng, mean, k, size):
    """NB(mean, k) draws (k may be infinite: Poisson); mean, k scalars or arrays."""
    mean = np.broadcast_to(np.asarray(mean, float), (size,))
    k = np.broadcast_to(np.asarray(k, float), (size,))
    out = np.empty(size, dtype=np.int64)
    inf = np.isinf(k)
    if inf.any():
        out[inf] = rng.poisson(mean[inf])
    if (~inf).any():
        kk, mm = k[~inf], mean[~inf]
        out[~inf] = rng.negative_binomial(kk, kk / (kk + mm))
    return out


def records_of(c, g, s):
    """(stages, counts) of the records of chamber, grid and slide counts."""
    stage = np.where(g > 0, 1, np.where(c > 0, 2, np.where(s > 0, 3, 0))).astype(np.int64)
    count = np.where(g > 0, g, np.where(c > 0, c, np.where(s > 0, s, 0))).astype(np.int64)
    return stage, count


def draw_field(rng, theta, lam, n):
    """n field samples at true EPG lam, draw order C, G, S: (stages, counts)."""
    r_c, k_c, r_s, k_s, p = theta
    c = draw_nb(rng, r_c * lam / F2, k_c, n)
    g = rng.binomial(c, p)
    s = draw_nb(rng, r_s * lam / F3, k_s, n)
    return records_of(c, g, s)


def draw_validation(rng, theta, arm):
    """Simulated spiked validation study in the 2013 design (8 levels x 20
    replicates), drawn in this order: chamber counts for all levels, then the
    grids (arm 0: G = Bin(C, p) on the same fillings; arm 1: a separate draw
    NB(p rC L / 15, kC)), then the slide counts. Returns three arrays of shape
    (8, 20): grids, chamber, slide."""
    r_c, k_c, r_s, k_s, p = theta
    n = N_REPLICATES
    chamber = np.array([draw_nb(rng, r_c * lev / F2, k_c, n) for lev in LEVELS])
    if arm == 0:
        grids = np.array([rng.binomial(chamber[i], p) for i in range(len(LEVELS))])
    else:
        grids = np.array([draw_nb(rng, p * r_c * lev / F2, k_c, n) for lev in LEVELS])
    slide = np.array([draw_nb(rng, r_s * lev / F3, k_s, n) for lev in LEVELS])
    return grids, chamber, slide


def ln_summaries(x):
    """Per-level mean and SD (n - 1) of ln(count + 1), rounded to two decimals
    as in the published tables; x has shape (levels, replicates)."""
    lx = np.log1p(np.asarray(x, dtype=float))
    mean_ln = np.array([np.round(row.mean(), 2) for row in lx])
    sd_ln = np.array([np.round(row.std(ddof=1), 2) for row in lx])
    return mean_ln, sd_ln


def fit_variant(x, factor, start=None):
    """`fit_count_model` on the rounded ln-moments of simulated counts (the
    package's fit of the built-in profiles). `start` as in the package."""
    mean_ln, sd_ln = ln_summaries(x)
    return fit_count_model(LEVELS, mean_ln, sd_ln, factor, start)


def fit_start(fit):
    """Starting point of a refit at a fitted model, as `bootstrap_count_model`
    uses it."""
    return (math.log(fit.recovery), math.log(min(fit.k, K_POISSON)))


def percentiles_inf(values, q):
    """np.percentile of values that may contain inf; nan (inf - inf) -> inf."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        with np.errstate(invalid="ignore"):
            out = np.percentile(np.asarray(values, dtype=float), q)
    out = np.asarray(out, dtype=float)
    out[np.isnan(out)] = np.inf
    return out


def build_profiles(fits, boots, percentiles):
    """Three MethodProfile objects (grids, chamber, slide) of a study: point
    values from `fits`, ranges from the percentiles of the bootstrap arrays
    `boots` ((n_boot, 2) of (recovery, k)) at the levels `percentiles`."""
    out = []
    for name, fit, b in zip(VARIANTS, fits, boots):
        rq = np.percentile(np.asarray(b[:, 0], dtype=float), percentiles)
        kq = percentiles_inf(b[:, 1], percentiles)
        out.append(MethodProfile(factor=VARIANT_FACTORS[name], recovery=float(fit.recovery),
                                 k=float(fit.k), percentiles=tuple(float(q) for q in percentiles),
                                 recovery_q=tuple(float(v) for v in rq),
                                 k_q=tuple(float(v) for v in kq), variant=name))
    return out


def box_contains(lo, hi, value):
    """True when value lies in [lo, hi]; a value of inf lies in a range with an
    infinite upper end and outside a range with a finite one."""
    if math.isinf(value):
        return math.isinf(hi)
    return lo <= value <= hi


# ---------------------------------------------------------------- enumeration
def _dist(mean, k):
    return poisson(mean) if math.isinf(k) else nbinom(k, k / (k + mean))


_ENUM = {}


def enumerate_records(theta, lam, eps):
    """All records with probability >= eps at true EPG lam: (stages, counts,
    probabilities, omitted mass), from scipy.stats pmfs only (independent of
    the package). Cached per process by (theta, lam, eps); the arrays are
    read-only."""
    key = (tuple(float(x) for x in theta), float(lam), float(eps))
    if key in _ENUM:
        return _ENUM[key]
    r_c, k_c, r_s, k_s, p = key[0]
    m_c, m_s = r_c * lam / F2, r_s * lam / F3
    d_c, d_g, d_s = _dist(m_c, k_c), _dist(p * m_c, k_c), _dist(m_s, k_s)

    def upto(d):
        return np.arange(1, int(d.isf(eps)) + 3)

    g, c, s = upto(d_g), upto(d_c), upto(d_s)
    p_c0 = float(d_c.pmf(0))
    probs = np.concatenate([d_g.pmf(g), d_c.pmf(c) * (1 - p) ** c, p_c0 * d_s.pmf(s),
                            [p_c0 * float(d_s.pmf(0))]])
    stages = np.concatenate([np.full(g.size, 1), np.full(c.size, 2), np.full(s.size, 3), [0]])
    counts = np.concatenate([g, c, s, [0]])
    keep = probs >= eps
    probs = np.ascontiguousarray(probs[keep], dtype=float)
    stages = stages[keep].astype(np.int64)
    counts = counts[keep].astype(np.int64)
    for a in (stages, counts, probs):
        a.setflags(write=False)
    out = (stages, counts, probs, max(0.0, 1.0 - float(probs.sum())))
    _ENUM[key] = out
    return out


def record_set(theta, lams, eps):
    """Set of (stage, count) of the enumerations at the lam values."""
    out = set()
    for lam in lams:
        st, ct, _, _ = enumerate_records(theta, lam, eps)
        out.update(zip(st.tolist(), ct.tolist()))
    return out


# ---------------------------------------------------------------- log-likelihood
def _lnb(x, m, k):
    """log P(X = x) for X ~ NB(mean m, dispersion k), Poisson for k = inf."""
    if math.isinf(k):
        if x == 0:
            return -m
        return x * math.log(m) - m - float(gammaln(x + 1))
    base = -k * math.log1p(m / k)
    if x == 0:
        return base
    return (float(gammaln(x + k) - gammaln(k) - gammaln(x + 1)) + base
            + x * (math.log(m) - math.log(k + m)))


def loglik(stage, count, lam, theta, factors=FACTORS):
    """Log-probability of the record (stage, count) at true EPG lam (scalar)."""
    r_c, k_c, r_s, k_s, p = theta
    m_c, m_s = r_c * lam / factors[1], r_s * lam / factors[2]
    if stage == 1:
        return _lnb(count, p * m_c, k_c)
    if stage == 2:
        return _lnb(count, m_c, k_c) + count * math.log1p(-p)
    if stage == 3:
        return _lnb(0, m_c, k_c) + _lnb(count, m_s, k_s)
    return _lnb(0, m_c, k_c) + _lnb(0, m_s, k_s)


def _lnb_vec(x, m, k):
    x = np.asarray(x, dtype=float)
    m = np.broadcast_to(np.asarray(m, dtype=float), x.shape)
    if math.isinf(k):
        return np.where(x > 0, x * np.log(m) - gammaln(x + 1), 0.0) - m
    return (gammaln(x + k) - gammaln(k) - gammaln(x + 1) - k * np.log1p(m / k)
            + np.where(x > 0, x * (np.log(m) - np.log(k + m)), 0.0))


def loglik_vec(stages, counts, lam, theta, factors=FACTORS):
    """Log-probabilities of several records at one true EPG lam."""
    r_c, k_c, r_s, k_s, p = theta
    m_c, m_s = r_c * lam / factors[1], r_s * lam / factors[2]
    stages = np.asarray(stages)
    counts = np.asarray(counts, dtype=float)
    out = np.empty(stages.shape, dtype=float)
    zc = _lnb(0, m_c, k_c)
    for st in (0, 1, 2, 3):
        m = stages == st
        if not m.any():
            continue
        c = counts[m]
        if st == 1:
            out[m] = _lnb_vec(c, p * m_c, k_c)
        elif st == 2:
            out[m] = _lnb_vec(c, m_c, k_c) + c * math.log1p(-p)
        elif st == 3:
            out[m] = zc + _lnb_vec(c, m_s, k_s)
        else:
            out[m] = zc + _lnb(0, m_s, k_s)
    return out


# ---------------------------------------------------------------- interval E
def protocol_thetas(protocol, level):
    """[point theta] for level None, else the consistent corner thetas of the
    parameter rectangle at the two-sided level `level`."""
    if level is None:
        return [P._point_theta(protocol)]
    return P._corner_thetas(protocol, level)


def interval_E_thetas(thetas, point, factors, stage, count, tail):
    """Estimate-ordered exact interval with per-tail level `tail`, envelope over
    the parameter sets `thetas`; the estimate uses `point`. Returns
    (estimate, lower, upper)."""
    est = P._mle(stage, count, point, factors)
    if stage == 0:
        limits = [(0.0, P._negative_upper(th, factors, tail)) for th in thetas]
    else:
        limits = [P._hull(stage, count, th, factors, tail) for th in thetas]
    lows, highs = zip(*limits)
    return est, min(min(lows), est), max(max(highs), est)


def interval_E(protocol, stage, count, tail, level=None):
    """`_limits` of the package with the per-tail level `tail` and the
    rectangle level `level` (None: point values only) as arguments: for
    tail = alpha/2, level None (no ranges) and tail = alpha/4,
    level = 1 - alpha/2 (ranges) it equals `sequential_epg`."""
    return interval_E_thetas(protocol_thetas(protocol, level), P._point_theta(protocol),
                             protocol.factors, stage, count, tail)


# ---------------------------------------------------------------- interval W
_W_SPAN = 12.0
_W_XTOL = 1e-12


def wilks_theta(stage, count, theta, cut, factors=FACTORS):
    """Wilks limits of a record at one parameter set: (lower, upper, mle,
    largest residual |2 (loglik(ref) - loglik(limit)) - cut| over the computed
    limits). The reference is the MLE (positive record) or lam = 1e-12
    (negative record). Raises ValueError (with the record and theta) when a
    root is not bracketed."""
    try:
        return _wilks_theta(stage, count, theta, cut, factors)
    except ValueError as exc:
        raise ValueError(f"Wilks limit of record ({stage}, {count}) at theta {theta}, "
                         f"cut {cut:.6g}: {exc}") from None


def _wilks_theta(stage, count, theta, cut, factors):
    half = cut / 2.0
    if stage == 0:
        ref = loglik(0, 0, 1e-12, theta, factors)

        def g(x):
            return ref - loglik(0, 0, math.exp(x), theta, factors) - half
        upper = math.exp(brentq(g, -12.0, 15.0, xtol=_W_XTOL))
        resid = abs(2 * (ref - loglik(0, 0, upper, theta, factors)) - cut)
        return 0.0, upper, 0.0, resid
    mle = P._mle(stage, count, theta, factors)
    x0 = math.log(mle)
    ref = loglik(stage, count, mle, theta, factors)

    def g(x):
        return ref - loglik(stage, count, math.exp(x), theta, factors) - half
    lower = math.exp(brentq(g, x0 - _W_SPAN, x0, xtol=_W_XTOL))
    upper = math.exp(brentq(g, x0, x0 + _W_SPAN, xtol=_W_XTOL))
    resid = max(abs(2 * (ref - loglik(stage, count, lower, theta, factors)) - cut),
                abs(2 * (ref - loglik(stage, count, upper, theta, factors)) - cut))
    return lower, upper, mle, resid


def interval_W_thetas(thetas, point, factors, stage, count, cut):
    """Wilks profile-likelihood interval (cut-off `cut` on 2 x the
    log-likelihood ratio), envelope over `thetas`, guarded by the point
    estimate. Returns (estimate, lower, upper, guard, residual, own) with
    guard True when the guard enlarged the envelope, residual the largest
    |2 dloglik - cut| at the computed limits and own True when every per-theta
    interval contains the MLE of its own theta."""
    est = P._mle(stage, count, point, factors)
    lows, highs, resid, own = [], [], 0.0, True
    for th in thetas:
        lo, hi, mle, r = wilks_theta(stage, count, th, cut, factors)
        lows.append(lo)
        highs.append(hi)
        resid = max(resid, r)
        own = own and (lo <= mle <= hi)
    lo, hi = min(lows), max(highs)
    guard = lo > est or hi < est
    return est, min(lo, est), max(hi, est), guard, resid, own


def interval_W(protocol, stage, count, cut, level=None):
    """Wilks interval of a record for a protocol (level None: point values)."""
    return interval_W_thetas(protocol_thetas(protocol, level), P._point_theta(protocol),
                             protocol.factors, stage, count, cut)


# ---------------------------------------------------------------- interval LR
#: ends of the grid of the likelihood-ratio intervals (the same in every mode)
LR_LO, LR_HI = 0.05, 60000.0
LR_EPS = 1e-12
LR_TOL = 1e-12


def lr_grid(step):
    """Grid of true EPG values of the likelihood-ratio intervals."""
    return np.exp(np.arange(math.log(LR_LO), math.log(LR_HI), step))


def _log_p_at_mle(stage, count, theta, factors=FACTORS):
    """log P_{est(r)}(r): the record's log-probability at its own MLE (the
    negative record at lam = 1e-300)."""
    if stage == 0:
        return loglik(0, 0, 1e-300, theta, factors)
    return loglik(stage, count, P._mle(stage, count, theta, factors), theta, factors)


def lr_order(theta, lam, cache=None):
    """Likelihood-ratio order of the records enumerated at lam (eps 1e-12):
    (stages, counts, probs, order, cum) with `order` the indices sorted by
    decreasing R = P_lam(r) / P_est(r) (ties by stage, then count) and `cum`
    the cumulative probabilities in that order."""
    st, ct, pr, _ = enumerate_records(theta, lam, LR_EPS)
    if cache is None:
        cache = {}
    ref = np.empty(st.size)
    for j, (s, c) in enumerate(zip(st.tolist(), ct.tolist())):
        v = cache.get((s, c))
        if v is None:
            v = cache[(s, c)] = _log_p_at_mle(s, c, theta)
        ref[j] = v
    log_r = loglik_vec(st, ct, lam, theta) - ref
    order = np.lexsort((ct, st, -log_r))
    cum = np.cumsum(pr[order])
    return st, ct, pr, order, cum


def lr_entry(theta, targets, grid):
    """Entry masses of the target records on the grid: entry[i, j] is the
    cumulative probability of the records ahead of target j in the
    likelihood-ratio order at grid[i] (inf when target j is not enumerated
    there). Target j is accepted at grid[i] for the mass m iff
    entry[i, j] < m - 1e-12, which is the same as: j belongs to the shortest
    prefix whose cumulative probability is >= m - 1e-12."""
    keys = np.array([s * 10 ** 6 + c for s, c in targets], dtype=np.int64)
    if np.any(np.diff(keys) <= 0):
        raise ValueError("targets must be sorted and distinct")
    entry = np.full((len(grid), len(targets)), np.inf)
    cache = {}
    for i, lam in enumerate(grid):
        st, ct, _, order, cum = lr_order(theta, float(lam), cache)
        before = np.concatenate([[0.0], cum[:-1]])
        rec = st[order] * 10 ** 6 + ct[order]
        pos = np.searchsorted(keys, rec)
        ok = (pos < keys.size)
        ok[ok] = keys[pos[ok]] == rec[ok]
        entry[i, pos[ok]] = before[ok]
    return entry


def lr_from_entry(entry, grid, mass, allow_absent=False):
    """(lower, upper, censored) arrays of the targets for the mass: the hull
    of the accepted grid points extended to the neighbouring grid points.
    With i_first and i_last the smallest and largest grid index at which a
    target is accepted, lower = 0 if i_first = 0 else grid[i_first - 1], and
    upper = grid[min(i_last + 1, n - 1)]; so for a true lam between two grid
    points every record accepted at either of them covers lam. `censored` is
    True when a target is accepted at the last grid point (its acceptance
    region reaches or passes the grid end; its upper limit is the last grid
    point and enters every table like any other limit). A target that is
    enumerated (probability >= 1e-12) at some grid value but accepted at
    none raises ValueError. A target enumerated at no grid value raises too,
    unless `allow_absent`: then its acceptance set at this parameter set is
    empty, its limits are nan and it is not censored (used for the corners
    of a rectangle, whose targets come from other parameter sets)."""
    acc = entry < mass - LR_TOL
    any_acc = acc.any(axis=0)
    present = np.isfinite(entry).any(axis=0)
    if np.any(present & ~any_acc):
        raise ValueError(f"{int((present & ~any_acc).sum())} target records enumerated but "
                         "accepted at no grid point")
    if not allow_absent and not np.all(any_acc):
        raise ValueError(f"{int((~any_acc).sum())} target records accepted at no grid point")
    n = acc.shape[0]
    first = np.argmax(acc, axis=0)
    last = n - 1 - np.argmax(acc[::-1], axis=0)
    lower = np.where(first == 0, 0.0, grid[np.maximum(first - 1, 0)])
    upper = grid[np.minimum(last + 1, n - 1)].astype(float)
    lower = np.where(any_acc, lower, np.nan)
    upper = np.where(any_acc, upper, np.nan)
    censored = any_acc & (last == n - 1)
    return lower, upper, censored


def lr_intervals(theta, mass, records, step):
    """Likelihood-ratio ordered exact intervals (Feldman-Cousins ordering) of
    `records` at one parameter set: {(stage, count): (lower, upper)}, the
    limits extended to the neighbouring grid points (`lr_from_entry`)."""
    targets = sorted(set(records))
    grid = lr_grid(step)
    lower, upper, _ = lr_from_entry(lr_entry(theta, targets, grid), grid, mass)
    return {r: (float(a), float(b)) for r, a, b in zip(targets, lower, upper)}


def lr_check(theta, lam, mass):
    """Mass rule at one grid value: (cumulative probability of the accepted
    records, accepted set from the prefix, accepted set from the entry
    masses agree)."""
    st, ct, pr, order, cum = lr_order(theta, lam)
    j = int(np.searchsorted(cum, mass - LR_TOL, side="left"))
    j = min(j, cum.size - 1)
    accepted = set(zip(st[order[:j + 1]].tolist(), ct[order[:j + 1]].tolist()))
    before = np.concatenate([[0.0], cum[:-1]])
    by_entry = set(zip(st[order][before < mass - LR_TOL].tolist(),
                       ct[order][before < mass - LR_TOL].tolist()))
    return float(cum[j]), accepted == by_entry


# ---------------------------------------------------------------- exact coverage
def exact_cell(theta, lam, intervals, eps):
    """Exact coverage of an interval table {(stage, count): (..., lo, hi)} at
    true EPG lam: (share, covered, width) arrays over the stages 0, 1, 2, 3
    (covered: probability of the records of the stage whose interval contains
    lam, lo <= lam <= hi; width: sum of p (hi - lo)) and the omitted mass. A
    record of the enumeration missing from the table is an error."""
    st, ct, pr, om = enumerate_records(theta, lam, eps)
    share = [0.0, 0.0, 0.0, 0.0]
    cov = [0.0, 0.0, 0.0, 0.0]
    wid = [0.0, 0.0, 0.0, 0.0]
    for s, c, p in zip(st.tolist(), ct.tolist(), pr.tolist()):
        row = intervals[(s, c)]
        lo, hi = row[-2], row[-1]
        share[s] += p
        if lo <= lam <= hi:
            cov[s] += p
        wid[s] += p * (hi - lo)
    return np.array(share), np.array(cov), np.array(wid), om


def se(c, n):
    """SE(c, n) = sqrt(max(c (1 - c), 1/n) / n)."""
    return math.sqrt(max(c * (1 - c), 1.0 / n) / n)


# ---------------------------------------------------------------- report helpers
class Numbers:
    """Formatting of table values that records every value which is not
    finite (criterion "every table value finite"); `k` values may be infinite
    where the column allows it."""

    def __init__(self):
        self.violations = []
        self.checked = 0

    def _check(self, x, where):
        if x is None:
            return None
        x = float(x)
        self.checked += 1
        if not math.isfinite(x):
            self.violations.append(where)
        return x

    def fix(self, x, digits=4, where="table"):
        """Fixed decimals; None gives "-"."""
        x = self._check(x, where)
        return "-" if x is None else f"{x:.{digits}f}"

    def sig(self, x, digits=6, where="table"):
        """Significant digits; None gives "-"."""
        x = self._check(x, where)
        return "-" if x is None else f"{x:.{digits}g}"

    def signed(self, x, digits=4, where="table"):
        x = self._check(x, where)
        return "-" if x is None else f"{x:+.{digits}f}"

    def kval(self, x, digits=3):
        """A dispersion: "inf" allowed (Poisson), nan is a violation."""
        if x is None:
            return "-"
        x = float(x)
        self.checked += 1
        if math.isinf(x) and x > 0:
            return "inf"
        if not math.isfinite(x):
            self.violations.append("k value")
            return "nan"
        return f"{x:.{digits}g}"


class Criterion:
    """Worst case of a criterion over its cells. kind "ge": margins, PASS when
    the smallest margin is >= 0; "count": violations, PASS when none; "info":
    information only (status info)."""

    def __init__(self, ident, text, kind="ge"):
        self.ident, self.text, self.kind = ident, text, kind
        self.cells = 0
        self.worst = None
        self.where = "-"
        self.violations = 0
        self.summary = None

    def margin(self, value, where):
        """A margin (>= 0 passes) for one cell; nan counts as the worst."""
        self.cells += 1
        value = float(value)
        if self.worst is not None and math.isnan(self.worst):
            return
        if self.worst is None or math.isnan(value) or value < self.worst:
            self.worst, self.where = value, where

    def count(self, bad, where):
        """A cell that passes or violates (counting criteria)."""
        self.cells += 1
        if bad:
            self.violations += 1
            if self.where == "-":
                self.where = where

    @property
    def status(self):
        if self.cells == 0:
            return "not evaluated"
        if self.kind == "info":
            return "info"
        if self.kind == "count":
            return "PASS" if self.violations == 0 else "FAIL"
        return "PASS" if self.worst is not None and self.worst >= 0 else "FAIL"

    def worst_text(self):
        if self.cells == 0:
            return "-"
        if self.kind == "info":
            return self.summary or "-"
        if self.kind == "count":
            return f"{self.violations} violations"
        if math.isnan(self.worst):
            return "nan"
        return f"{self.worst:+.4g}"


def overall(criteria):
    """"PASS" or "FAIL (<ids>)" over the hard criteria."""
    failed = [c.ident for c in criteria if c.status == "FAIL"]
    return "PASS" if not failed else f"FAIL ({', '.join(failed)})"


def criteria_table(criteria):
    lines = ["| ID | Criterion | Cells | Worst margin | Worst cell | Status |",
             "|---|---|---:|---:|---|---|"]
    for c in criteria:
        lines.append(f"| {c.ident} | {c.text} | {c.cells} | {c.worst_text()} | {c.where} | "
                     f"{c.status} |")
    return lines


def conf_label(conf):
    return f"{conf:.3f}".rstrip("0") if conf != 0.9 else "0.90"


def stage_label(st):
    return STAGE_NAMES[st]
