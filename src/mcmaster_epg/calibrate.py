"""Calibration of a McMaster procedure from one's own spiked samples.

Input: one row per independently prepared spiked sample, with the spiking
level (eggs per gram) and the number of eggs counted in one reading. The
counts are modelled as negative binomial with mean recovery * level /
factor and dispersion k (Poisson when k = inf), fitted by maximum
likelihood. The result is a method profile (`profile.MethodProfile`) that
every other calculation of the package accepts, and a report.

Checks reported with the estimates:

* linearity: log mean count = a + b log level, likelihood-ratio test of
  b = 1 (the proportional model that a single recovery assumes);
* overdispersion: likelihood-ratio test of Poisson against negative
  binomial (boundary-corrected: half the chi-square tail);
* detection: LOD50 and LOD95 of the count model, and as a check the
  two-parameter detection curve fitted to the share of positive samples,
  with its parametric-bootstrap goodness of fit;
* predicted against observed mean counts and shares of positive samples
  at every level.

Uncertainty: profile-likelihood intervals for recovery, k and the limits
of detection under the count model. The ranges of recovery and k that the
herd calculations use are profile-likelihood intervals at the matching
levels (stored in the profile as percentiles), and the calibration data are
stored in the profile, so that every result can be reproduced.
"""

import csv
from dataclasses import dataclass
from functools import lru_cache
import io
import math

import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.special import gammaln
from scipy.stats import chi2

from .counts import K_POISSON
from .detection import fit_curve, goodness_of_fit
from .profile import PERCENTILES, MethodProfile

_LOG_K = (math.log(1e-3), math.log(K_POISSON))


def read_spiked(path):
    """Levels and counts from a CSV file with the columns `level` and
    `count`; comma, semicolon or tab separated, decimal comma accepted.
    Other columns are ignored."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return parse_spiked(fh.read())


def parse_spiked(text):
    """As read_spiked, from the text of the file."""
    if not text.strip():
        raise ValueError("empty file")
    first = text.splitlines()[0]
    delim = max((";", "\t", ","), key=first.count)
    rows = list(csv.DictReader(io.StringIO(text), delimiter=delim))
    if not rows:
        raise ValueError("no rows")
    names = {name.strip().lower(): name for name in rows[0]}
    if "level" not in names or "count" not in names:
        raise ValueError("the file needs the columns 'level' and 'count'")
    levels, counts = [], []
    for row in rows:
        lv, ct = row[names["level"]].strip(), row[names["count"]].strip()
        if not lv and not ct:
            continue
        levels.append(float(lv.replace(",", ".")))
        counts.append(int(ct))
    return np.array(levels), np.array(counts)


def _check(levels, counts):
    levels = np.asarray(levels, dtype=float)
    counts = np.asarray(counts)
    if levels.shape != counts.shape or levels.ndim != 1:
        raise ValueError("levels and counts must be two lists of the same length")
    if np.any(levels <= 0):
        raise ValueError("spiking levels must be positive (unspiked samples are not used)")
    if np.any(counts < 0) or np.any(counts != np.round(counts)):
        raise ValueError("counts must be non-negative integers")
    if np.unique(levels).size < 2:
        raise ValueError("at least two spiking levels are needed")
    if counts.sum() == 0:
        raise ValueError("no eggs were counted at any level")
    return levels, counts.astype(int)


def _nb_ll(y, mu, k):
    if math.isinf(k):
        return float((y * np.log(mu) - mu - gammaln(y + 1)).sum())
    return float((gammaln(y + k) - gammaln(k) - gammaln(y + 1)
                  + k * np.log(k / (k + mu)) + y * np.log(mu / (k + mu))).sum())


def _fit(levels, y, factor, start=None, slope=False):
    """Maximum-likelihood fit. Returns (recovery or intercept, k, b, loglik).
    With slope=True the mean is exp(a) * (level / factor) ** b."""
    x = levels / factor

    def mean(par):
        return np.exp(par[0]) * (x ** par[2] if slope else x)

    def nll(par):
        if not _LOG_K[0] <= par[1] <= _LOG_K[1]:
            return 1e300
        return -_nb_ll(y, mean(par), math.exp(par[1]))

    r0 = math.log(y.sum() / x.sum())
    starts = [start] if start is not None else [(r0, 0.0), (r0, 3.0), (r0, -1.5)]
    if slope:
        starts = [tuple(s[:2]) + (1.0,) for s in starts]
    best = None
    for st in starts:
        res = minimize(nll, st, method="Nelder-Mead",
                       options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 4000})
        if best is None or res.fun < best.fun:
            best = res
    # Poisson limit
    if slope:
        pois = minimize(lambda p: -_nb_ll(y, np.exp(p[0]) * x ** p[1], math.inf),
                        (best.x[0], best.x[2]), method="Nelder-Mead",
                        options={"xatol": 1e-8, "fatol": 1e-10})
        ll_p, par_p = -pois.fun, (pois.x[0], math.inf, pois.x[1])
    else:
        r_p = y.sum() / x.sum()
        ll_p, par_p = _nb_ll(y, r_p * x, math.inf), (math.log(r_p), math.inf, 1.0)
    k = math.exp(best.x[1])
    if ll_p >= -best.fun - 1e-9 or k >= 0.999 * K_POISSON:
        return math.exp(par_p[0]), math.inf, par_p[2], ll_p
    return math.exp(best.x[0]), k, (best.x[2] if slope else 1.0), -best.fun


def _mean_lod(p, k):
    """Mean count at which P(count >= 1) = p."""
    return -math.log1p(-p) if math.isinf(k) else k * ((1 - p) ** (-1 / k) - 1)


def _profile_recovery(levels, y, factor, r):
    x = levels / factor
    res = minimize_scalar(lambda t: -_nb_ll(y, r * x, math.exp(t)), bounds=_LOG_K,
                          method="bounded", options={"xatol": 1e-8})
    return max(-res.fun, _nb_ll(y, r * x, math.inf))


def _profile_k(levels, y, factor, k):
    x = levels / factor
    if math.isinf(k):
        return _nb_ll(y, (y.sum() / x.sum()) * x, math.inf)
    c = math.log(y.sum() / x.sum())
    res = minimize_scalar(lambda t: -_nb_ll(y, math.exp(t) * x, k), bounds=(c - 5, c + 5),
                          method="bounded", options={"xatol": 1e-9})
    return -res.fun


def _profile_lod(levels, y, factor, p, lod):
    """Log-likelihood maximised over k with recovery set so that the limit
    of detection at probability p equals `lod`."""
    x = levels / factor

    def ll(k):
        return _nb_ll(y, factor * _mean_lod(p, k) / lod * x, k)

    res = minimize_scalar(lambda t: -ll(math.exp(t)), bounds=_LOG_K, method="bounded",
                          options={"xatol": 1e-8})
    return max(-res.fun, ll(math.inf))


def _interval(profile, centre, loglik, conf, span=10.0):
    """Profile-likelihood interval on the log scale around log(centre);
    0 or inf when the profile does not fall below the cut within span."""
    cut = chi2.ppf(conf, 1) / 2

    def g(t):
        return profile(math.exp(t)) - (loglik - cut)

    c = math.log(centre)
    lo = math.exp(brentq(g, c - span, c, xtol=1e-9)) if g(c - span) < 0 else 0.0
    hi = math.exp(brentq(g, c, c + span, xtol=1e-9)) if g(c + span) < 0 else math.inf
    return lo, hi


def recovery_interval(levels, y, factor, recovery, loglik, conf=0.95):
    """Profile-likelihood interval for recovery (k profiled out)."""
    return _interval(lambda r: _profile_recovery(levels, y, factor, r), recovery, loglik, conf)


def k_interval(levels, y, factor, k, loglik, conf=0.95):
    """Profile-likelihood interval for k (recovery profiled out); the upper
    limit is inf when Poisson counts are not rejected, the lower limit at
    most the search bound 0.001."""
    cut = chi2.ppf(conf, 1) / 2
    lo_b, hi_b = math.exp(_LOG_K[0]), math.exp(_LOG_K[1])

    def g(kk):
        return _profile_k(levels, y, factor, kk) - (loglik - cut)

    centre = hi_b if math.isinf(k) else k
    lo = (math.exp(brentq(lambda t: g(math.exp(t)), _LOG_K[0], math.log(centre), xtol=1e-9))
          if g(lo_b) < 0 else lo_b)
    if math.isinf(k) or g(math.inf) >= 0:
        return lo, math.inf
    hi = (math.exp(brentq(lambda t: g(math.exp(t)), math.log(k), _LOG_K[1], xtol=1e-9))
          if g(hi_b) < 0 else math.inf)
    return lo, hi


def lod_interval(levels, y, factor, p, conf=0.95):
    """Limit of detection at probability p under the fitted count model,
    with a profile-likelihood interval: (estimate, low, high)."""
    levels, y = _check(levels, y)
    r, k, _, ll = _fit(levels, y, factor)
    est = factor * _mean_lod(p, k) / r
    lo, hi = _interval(lambda v: _profile_lod(levels, y, factor, p, v), est, ll, conf)
    return est, lo, hi


@lru_cache(maxsize=None)
def count_model_lod(counts_data, factor, p, conf):
    """lod_interval for data stored in a profile (cached)."""
    levels, counts = counts_data
    return lod_interval(np.array(levels), np.array(counts), factor, p, conf)


@dataclass(frozen=True)
class Calibration:
    profile: MethodProfile
    recovery_ci: tuple
    k_ci: tuple
    linearity_slope: float
    linearity_p: float
    overdispersion_p: float
    curve_limits: dict    # LOD50 / LOD95 of the detection curve, or None
    detection_gof_p: float
    table: tuple          # per level: (level, n, mean, sd, positive share, predicted mean, predicted positive share)
    n_gof: int
    notes: tuple


def calibrate(levels, counts, factor, name="", n_gof=1000, seed=2013, conf=0.95):
    """Fit a profile to spiked samples (one count per independently prepared
    sample). `factor` is the nominal multiplication factor of the reading.
    n_gof: replicates of the goodness-of-fit bootstrap of the detection
    curve (0 skips it)."""
    levels, y = _check(levels, counts)
    factor = float(factor)
    r, k, _, ll = _fit(levels, y, factor)
    r_ci = recovery_interval(levels, y, factor, r, ll, conf)
    k_ci = k_interval(levels, y, factor, k, ll, conf)
    _, _, b, ll_slope = _fit(levels, y, factor, slope=True)
    lin_p = float(chi2.sf(max(0.0, 2 * (ll_slope - ll)), 1))
    ll_pois = _profile_k(levels, y, factor, math.inf)
    over_p = 1.0 if math.isinf(k) else float(0.5 * chi2.sf(max(0.0, 2 * (ll - ll_pois)), 1))

    # parameter ranges at every stored percentile, from profile-likelihood
    # intervals of the matching two-sided level
    r_iv, k_iv = {}, {}
    for q in PERCENTILES:
        level = round(1 - 2 * min(q, 100 - q) / 100, 6)
        if level not in r_iv:
            r_iv[level] = recovery_interval(levels, y, factor, r, ll, level)
            k_iv[level] = k_interval(levels, y, factor, k, ll, level)
    pick = (lambda iv, q: iv[round(1 - 2 * min(q, 100 - q) / 100, 6)][0 if q < 50 else 1])
    r_q = tuple(pick(r_iv, q) for q in PERCENTILES)
    k_q = tuple(pick(k_iv, q) for q in PERCENTILES)

    # per-level summary and detection curve (as a check)
    rows, lv_u, pos_u, n_u = [], [], [], []
    for lv in np.unique(levels):
        ys = y[levels == lv]
        m_pred = r * lv / factor
        p_pred = -math.expm1(-m_pred) if math.isinf(k) else 1 - (1 + m_pred / k) ** (-k)
        rows.append((float(lv), int(ys.size), float(ys.mean()),
                     float(ys.std(ddof=1)) if ys.size > 1 else float("nan"),
                     float((ys > 0).mean()), m_pred, p_pred))
        lv_u.append(float(lv))
        pos_u.append(int((ys > 0).sum()))
        n_u.append(int(ys.size))
    n_det = n_u[0] if len(set(n_u)) == 1 else tuple(n_u)
    detection = (tuple(lv_u), tuple(pos_u), n_det)
    notes = []
    try:
        curve = fit_curve(*detection)
        curve_limits = {name_: (curve.lod(pp),) + curve.lod_ci(pp, conf)
                        for name_, pp in (("lod50", 0.5), ("lod95", 0.95))}
        gof_p = goodness_of_fit(curve, n_boot=n_gof, seed=seed) if n_gof else float("nan")
    except ValueError:
        detection, curve_limits, gof_p = None, None, float("nan")
        notes.append("Every sample at every level was positive (or every one negative), "
                     "so no detection curve can be fitted as a check.")
    if lin_p < 0.05:
        notes.append(f"Mean counts are not proportional to the level (slope {b:.2f} on the "
                     f"log scale, p = {lin_p:.3g}); a single recovery describes the data "
                     "only approximately. Check the lowest and highest levels.")
    if detection is not None and n_gof and gof_p < 0.05:
        notes.append(f"The detection curve fits poorly (p = {gof_p:.3g}).")

    profile = MethodProfile(
        factor=factor, recovery=r, k=k, percentiles=PERCENTILES, recovery_q=r_q, k_q=k_q,
        detection=detection, counts_data=(tuple(float(v) for v in levels),
                                          tuple(int(v) for v in y)),
        correction_source="calibrated recovery", max_level=float(levels.max()),
        name=name or "calibrated", source="calibrated")
    return Calibration(profile, r_ci, k_ci, b, lin_p, over_p, curve_limits, gof_p, tuple(rows),
                       n_gof, tuple(notes))


def report(cal, conf=0.95):
    """Calibration report in Markdown."""
    p = cal.profile
    fmt_k = (lambda v: "inf" if math.isinf(v) else f"{v:.3g}")
    w = []
    w.append(f"# Calibration: {p.name}")
    w.append("")
    n = sum(row[1] for row in cal.table)
    w.append(f"{n} spiked samples at {len(cal.table)} levels "
             f"({cal.table[0][0]:g} to {cal.table[-1][0]:g} eggs/g); nominal factor {p.factor:g}.")
    w.append("")
    w.append("## Estimates")
    w.append("")
    w.append("| Parameter | Estimate | 95% interval |")
    w.append("|---|---:|---:|")
    w.append(f"| Recovery | {p.recovery:.3f} | {cal.recovery_ci[0]:.3f} to {cal.recovery_ci[1]:.3f} "
             "(profile likelihood) |")
    w.append(f"| Corrected factor (factor / recovery) | {p.effective_factor:.1f} | "
             f"{p.factor / cal.recovery_ci[1]:.1f} to "
             f"{(p.factor / cal.recovery_ci[0]) if cal.recovery_ci[0] > 0 else math.inf:.1f} |")
    w.append(f"| Dispersion k | {fmt_k(p.k)} | {fmt_k(cal.k_ci[0])} to {fmt_k(cal.k_ci[1])} "
             "(profile likelihood) |")
    limits = p.limits(conf)
    for key, label in (("lod50", "LOD50 (eggs/g)"), ("lod95", "LOD95 (eggs/g)")):
        est, lo, hi = limits[key]
        extra = ", extrapolated" if p.extrapolated(est) else ""
        w.append(f"| {label} | {est:.1f} | {lo:.1f} to {fmt_k(hi) if math.isinf(hi) else f'{hi:.1f}'} "
                 f"(count model, profile likelihood{extra}) |")
    w.append("")
    w.append("## Checks")
    w.append("")
    w.append(f"- Linearity: slope of log mean count on log level {cal.linearity_slope:.3f}; "
             f"test of slope 1: p = {cal.linearity_p:.3g}.")
    w.append(f"- Overdispersion against Poisson: p = {cal.overdispersion_p:.3g}.")
    if cal.curve_limits is not None:
        c = p.curve()
        (a50, l50, h50), (a95, l95, h95) = cal.curve_limits["lod50"], cal.curve_limits["lod95"]
        gof = (f"; goodness of fit p = {cal.detection_gof_p:.3g}"
               if not math.isnan(cal.detection_gof_p) else "")
        w.append(f"- Detection curve fitted to the share of positive samples (independent of "
                 f"the count model): LOD50 {a50:.1f} ({l50:.1f} to {h50:.1f}), LOD95 "
                 f"{a95:.1f} ({l95:.1f} to {fmt_k(h95) if math.isinf(h95) else f'{h95:.1f}'}), "
                 f"slope {c.slope:.2f} (1 = Poisson-like){gof}.")
    w.append("")
    w.append("## Levels")
    w.append("")
    w.append("| Level (eggs/g) | Samples | Mean count | SD | Positive | Predicted mean | Predicted positive |")
    w.append("|---:|---:|---:|---:|---:|---:|---:|")
    for lv, n_i, m, sd, pos, mp, pp in cal.table:
        w.append(f"| {lv:g} | {n_i} | {m:.2f} | {sd:.2f} | {pos:.0%} | {mp:.2f} | {pp:.0%} |")
    if cal.notes:
        w.append("")
        w.append("## Notes")
        w.append("")
        for note in cal.notes:
            w.append(f"- {note}")
    w.append("")
    w.append("Model: counts negative binomial with mean recovery x level / factor and "
             "dispersion k, fitted by maximum likelihood; each row is assumed to be an "
             "independently prepared spiked sample.")
    return "\n".join(w) + "\n"
