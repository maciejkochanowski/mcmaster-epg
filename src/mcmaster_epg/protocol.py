"""The sequential McMaster reading protocol: two grids, then the whole chamber,
then a flotation slide.

The laboratory procedure reads a sample on the two grids of the chamber
(nominal factor 50). If the grids hold no eggs, the whole chamber is read
(factor 15). If that is empty too, a flotation slide is read (factor 7). The
record is the pair (stage, count); most laboratories keep only the product
`count x factor`. This module gives the likelihood of such records, an
estimate with an exact confidence interval for the true EPG of the sample
(exact in the sense of the coverage statement of `sequential_epg`: over the
whole distribution of records, not conditional on the stage), the detection
limits of the protocol, the reconstruction of the stage from a
bare EPG value, a consistency check of recorded values, and the probabilities
needed for tables and for later herd analysis.

Model
-----
With lam the true EPG, C the chamber count, G the grid count and S the slide
count, the chamber (profile of the second stage) has mean `mC = rC * lam / f2`
and the slide mean `mS = rS * lam / f3` (r = recovery, f = factor). Then

* C is negative binomial with mean mC and dispersion kC (Poisson when kC is
  infinite);
* G given C is binomial(C, p): the grids are part of the same chamber filling,
  p being the share of the chamber's eggs that lie in the grids;
* S is negative binomial with mean mS and dispersion kS, independent of C and
  G given lam (the slide is a separate preparation).

The probability of a record is

======================  ====================================
record                  probability at lam
======================  ====================================
stage 1, g > 0 eggs     P(G = g), negative binomial (p*mC, kC)
stage 2, c > 0 eggs     P(C = c) (1 - p)^c
stage 3, s > 0 eggs     P(C = 0) P(S = s)
negative                P(C = 0) P(S = 0)
======================  ====================================

The zeros of the earlier stages are part of every record, so the likelihood
is not biased by the stopping rule, whereas the stored value `count x factor`
is (see `expected_recorded_epg`).

The share p is a property of the protocol. By default it is derived from the
profiles, p = (f2 / f1) * (rG / rC), which makes the mean of G equal to the
grid profile's own mean count. It can also be given explicitly (sensitivity
analysis, typically 0.3 to 0.5).

Limitation: the dispersion of the grid profile is not used. In the nested
model the marginal of G is negative binomial with the dispersion of the
chamber (mean p * mC). For the built-in A. suum / pig profiles the grid
profile has k = 5.84 while the chamber is Poisson.

Assumptions: independent preparations, no false positives, and the profiles
describe the sample.

Reference: Kochanowski M, Dabrowska J, Karamon J, Cencek T, Osinski Z (2013).
Folia Parasitologica 60(3): 264-272, doi 10.14411/fp.2013.030.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache
import itertools
import math
import numbers
from collections.abc import Sequence

import numpy as np
from numpy.typing import ArrayLike
from scipy.optimize import brentq
from scipy.special import betainc, pdtr, pdtrc
from scipy.stats import nbinom, poisson

from .profile import MethodProfile, builtin_profile

#: a stage designation: 1, 2, 3, 0, a label or "negative"
StageLike = int | str
#: float for scalar input, 1-D array for array input
FloatOrArray = float | np.ndarray

__all__ = [
    "AMBIGUITY_WEIGHT", "DEFAULT_ALPHA", "DEFAULT_STAGES", "RecordCandidate", "RecordCheck",
    "SequentialProtocol", "SequentialResult", "check_record", "expected_recorded_epg",
    "protocol_detection", "protocol_lod", "reconstruct_record", "record_likelihood",
    "recorded_epg_bias", "sequential_epg", "stage_detection", "stage_probabilities",
]

#: variants of the three stages (grids, whole chamber, flotation slide)
DEFAULT_STAGES = ("two_grids", "whole_chamber", "flotation_slide")
#: plausibility threshold of `check_record`
DEFAULT_ALPHA = 0.01
#: best-candidate weight below which a record is called ambiguous
AMBIGUITY_WEIGHT = 0.95

#: search range of log(EPG) for all root finders
_LOG_LO, _LOG_HI = -30.0, 30.0
_XTOL = 1e-12
#: cap of a derived upper end of p
_P_CAP = 1.0 - 1e-9
_MULTIPLE_TOL = 1e-9
_NEGATIVE = "negative"
_METHOD = "exact, estimate order"
_TOO_LARGE = "count too large for the search range"
#: relative tolerance under which two estimates are the same outcome (a tie)
_TIE_TOL = 1e-9
#: grid scan of the acceptance set: points and initial half-width on log(EPG)
_GRID_POINTS = 1001
_HALF_WIDTH = math.log(1000.0)


# ---------------------------------------------------------------- profiles
@lru_cache(maxsize=None)
def _builtin(variant, species, matrix):
    return builtin_profile(variant, species, matrix, strict=True)


def _is_integer(x):
    return isinstance(x, (numbers.Integral, np.integer)) and not isinstance(x, (bool, np.bool_))


def _is_real(x):
    return isinstance(x, (numbers.Real, np.integer, np.floating)) \
        and not isinstance(x, (bool, np.bool_))


def _check_p(p):
    if p is None:
        return None
    if not _is_real(p) or not math.isfinite(p) or not 0 < p < 1:
        raise ValueError("p must be None or a number strictly between 0 and 1")
    return float(p)


class SequentialProtocol:
    """The three-stage protocol: grids, whole chamber, flotation slide.

    Arguments
    ---------
    stages : sequence of exactly three items (grids, whole chamber, slide; the
        roles are positional). Each is a variant name (resolved with
        `builtin_profile(variant, species, matrix, strict=True)`; `species=None`
        gives the nominal profile, no egg loss, Poisson counts) or a
        `MethodProfile`, used as it is (`species` and `matrix` are then ignored
        for that item).
    p : None (derive it from the profiles, p = (f2 / f1) * (rG / rC)) or the
        share of the chamber's eggs lying in the grids, 0 < p < 1.
    species, matrix : used for the variant names.

    Raises ValueError (wrong number of stages, unknown variant, p outside
    (0, 1) or outside (0, 1) when derived, labels not distinct) and TypeError
    (an item that is neither a name nor a MethodProfile).

    The object is immutable by convention; equality and hash use the three
    profiles and the given p, so that results can be cached on it.

    Attributes: `profiles`, `labels`, `factors` (nominal factors f1, f2, f3),
    `p` (point value), `p_given`, `p_source` ("given" or "profiles"),
    `has_ranges`.
    """

    def __init__(self, stages: Sequence[str | MethodProfile] = DEFAULT_STAGES,
                 p: float | None = None, *,
                 species: str | None = None, matrix: str = "dog") -> None:
        if isinstance(stages, (str, bytes)):
            raise TypeError("stages must be a sequence of three variant names or profiles")
        try:
            stages = tuple(stages)
        except TypeError:
            raise TypeError("stages must be a sequence of three variant names or "
                            "profiles") from None
        if len(stages) != 3:
            raise ValueError("stages must have exactly three items "
                             "(grids, whole chamber, flotation slide)")
        profiles, labels = [], []
        for i, item in enumerate(stages):
            if isinstance(item, str):
                profile = _builtin(item, species, matrix)
                label = item
            elif isinstance(item, MethodProfile):
                profile = item
                label = item.variant if item.variant is not None else f"stage_{i + 1}"
            else:
                raise TypeError("each stage must be a variant name or a MethodProfile")
            profiles.append(profile)
            labels.append(label)
        if len(set(labels)) != 3:
            raise ValueError(f"stage labels must be distinct, got {labels}")
        if _NEGATIVE in labels:
            raise ValueError(f"{_NEGATIVE!r} cannot be used as a stage label")
        self.profiles = tuple(profiles)
        self.labels = tuple(labels)
        self.factors = tuple(float(q.factor) for q in profiles)
        self.p_given = _check_p(p)
        if self.p_given is None:
            f1, f2, _ = self.factors
            grid, chamber = profiles[0], profiles[1]
            derived = (f2 / f1) * (grid.recovery / chamber.recovery)
            if not 0 < derived < 1:
                raise ValueError(f"p derived from the profiles is {derived:.4g}, outside "
                                 "(0, 1); pass p explicitly")
            self.p = float(derived)
            self.p_source = "profiles"
        else:
            self.p = self.p_given
            self.p_source = "given"

    # ------------------------------------------------------------ identity
    def _key(self):
        return self.profiles, self.p_given

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, SequentialProtocol):
            return NotImplemented
        return self._key() == other._key()

    def __hash__(self) -> int:
        return hash((tuple((q.factor, q.recovery, q.k, q.percentiles, q.recovery_q, q.k_q)
                           for q in self.profiles), self.p_given))

    def __repr__(self) -> str:
        return f"SequentialProtocol(stages={self.labels!r}, p={self.p_given!r})"

    # ------------------------------------------------------------ properties
    @property
    def has_ranges(self) -> bool:
        """True when at least one profile carries parameter percentiles."""
        return any(q.has_ranges for q in self.profiles)

    def p_range(self, level: float) -> tuple[float, float]:
        """(p_lo, p_hi) at the percentile level `level`. For a derived p,
        p_lo = (f2/f1) rG_lo / rC_hi and p_hi = (f2/f1) rG_hi / rC_lo (capped
        below 1); an explicit p, or a protocol without ranges, gives (p, p).

        Informational only: the interval of `sequential_epg` no longer uses
        these ends as independent corners; it derives p at each corner from
        that corner's own rG and rC."""
        if self.p_given is not None or not self.has_ranges:
            return self.p, self.p
        f1, f2, _ = self.factors
        (g_lo, g_hi), _ = self._ends(0, level)
        (c_lo, c_hi), _ = self._ends(1, level)
        lo = (f2 / f1) * g_lo / c_hi
        hi = (f2 / f1) * g_hi / c_lo
        return min(lo, _P_CAP), min(hi, _P_CAP)

    def _ends(self, i, level):
        """((recovery_lo, recovery_hi), (k_lo, k_hi)) of profile i."""
        profile = self.profiles[i]
        try:
            return profile.ranges(level)
        except ValueError:
            raise ValueError(f"no stored percentiles for level {level:.6g} in the profile "
                             f"of stage {self.labels[i]!r}; supported: "
                             f"{self._supported_levels()}") from None

    def _supported_levels(self):
        """Percentile levels stored in all profiles that have ranges."""
        sets = [{round(1 - 2 * q / 100, 6) for q in prof.percentiles if q < 50}
                for prof in self.profiles if prof.has_ranges]
        return sorted(set.intersection(*sets)) if sets else []

    def stage_number(self, stage: StageLike | None, allow_unknown: bool = False) -> int | None:
        """Stage designation as a number: 0 (negative), 1, 2 or 3.

        Accepts the integers 1, 2, 3 (numpy integers allowed, bool rejected),
        0 or "negative" for a negative record, or a label. None gives None
        when `allow_unknown` is true; anything else raises ValueError."""
        if stage is None:
            if allow_unknown:
                return None
            raise ValueError("stage is required")
        if _is_integer(stage):
            if int(stage) in (0, 1, 2, 3):
                return int(stage)
            raise ValueError("stage must be 0 (negative), 1, 2 or 3")
        if isinstance(stage, str):
            if stage == _NEGATIVE:
                return 0
            if stage in self.labels:
                return self.labels.index(stage) + 1
            raise ValueError(f"unknown stage {stage!r}; expected one of "
                             f"{self.labels + (_NEGATIVE,)}")
        raise ValueError(f"cannot interpret {stage!r} as a stage")

    def stage_label(self, number: int) -> str:
        """"negative" for 0, else the label of the stage."""
        return _NEGATIVE if number == 0 else self.labels[number - 1]

    def describe(self) -> str:
        """Short text: labels, factors, recoveries, dispersions and p."""
        parts = []
        for label, q in zip(self.labels, self.profiles):
            k = "inf" if math.isinf(q.k) else f"{q.k:.3g}"
            parts.append(f"{label} (factor {q.factor:g}, recovery {q.recovery:.3g}, k {k})")
        return (f"sequential protocol: {'; '.join(parts)}; "
                f"p = {self.p:.4g} ({self.p_source})")


def _check_protocol(protocol):
    if not isinstance(protocol, SequentialProtocol):
        raise TypeError("protocol must be a SequentialProtocol")


# ---------------------------------------------------------------- parameters
def _point_theta(protocol):
    """(rC, kC, rS, kS, p) of the point set."""
    chamber, slide = protocol.profiles[1], protocol.profiles[2]
    return chamber.recovery, chamber.k, slide.recovery, slide.k, protocol.p


def _corner_thetas(protocol, level):
    """Consistent corner sets (rC, kC, rS, kS, p) of the parameter rectangle
    at `level`.

    With a derived p the corners are the product of the two ends of
    (rG, rC, kC, rS, kS) and p = (f2 / f1) rG / rC (capped below 1) is computed
    at each corner from its own rG and rC; the grid profile's k is not used.
    With an explicit p the corners are the product of the ends of
    (rC, kC, rS, kS) and p stays fixed. Reason: with a derived p the mean grid
    count p mC = rG lam / f1 does not depend on rC, so independent p and rC
    ends would cross them and inflate stage-1 limits (by up to about 1.2)."""
    (rc_lo, rc_hi), (kc_lo, kc_hi) = protocol._ends(1, level)
    (rs_lo, rs_hi), (ks_lo, ks_hi) = protocol._ends(2, level)
    rest = ((kc_lo, kc_hi), (rs_lo, rs_hi), (ks_lo, ks_hi))
    if protocol.p_given is not None:
        p = protocol.p_given
        corners = ((r_c, k_c, r_s, k_s, p)
                   for r_c, k_c, r_s, k_s in itertools.product((rc_lo, rc_hi), *rest))
    else:
        f1, f2, _ = protocol.factors
        (rg_lo, rg_hi), _ = protocol._ends(0, level)
        corners = ((r_c, k_c, r_s, k_s, min((f2 / f1) * r_g / r_c, _P_CAP))
                   for r_g, r_c, k_c, r_s, k_s in itertools.product(
                       (rg_lo, rg_hi), (rc_lo, rc_hi), *rest))
    return list(dict.fromkeys(corners))


def _check_conf(conf):
    if not _is_real(conf) or not 0 < conf < 1:
        raise ValueError("conf must be between 0 and 1")
    return float(conf)


# ---------------------------------------------------------------- probabilities
def _log_pgf0(m, k, q):
    """log E[(1 - q)^X] for X negative binomial (mean m, dispersion k); this is
    log P(X = 0) for q = 1. Works for scalars and arrays."""
    m = np.asarray(m, dtype=float)
    if math.isinf(k):
        return -q * m
    return -k * np.log1p(q * m / k)


def _nb_cdf(c, m, k):
    """P(X <= c) for X negative binomial (mean m, dispersion k; k may be inf),
    c an integer, m a scalar or an array."""
    m = np.asarray(m, dtype=float)
    if c < 0:
        return np.zeros_like(m)
    if math.isinf(k):
        return pdtr(c, m)
    return betainc(k, c + 1, k / (k + m))


def _nb_sf(c, m, k):
    """P(X > c), same arguments as `_nb_cdf`."""
    m = np.asarray(m, dtype=float)
    if c < 0:
        return np.ones_like(m)
    if math.isinf(k):
        return pdtrc(c, m)
    return betainc(c + 1, k, m / (k + m))


def _z_sf(c, m_c, k_c, p):
    """P(G = 0, C > c) for c >= 0 in closed form (m_c scalar or array).

    Given G = 0 the chamber count is Poisson(m_c (1 - p)) for infinite k_c and
    negative binomial with success probability (k + p m) / (k + m) otherwise;
    P(G = 0) is the factor in front."""
    m_c = np.asarray(m_c, dtype=float)
    if math.isinf(k_c):
        return np.exp(-p * m_c) * pdtrc(c, m_c * (1 - p))
    pre = np.exp(-k_c * np.log1p(p * m_c / k_c))
    return pre * betainc(c + 1, k_c, m_c * (1 - p) / (k_c + m_c))


def _root(f):
    """Root of f(log lam) on the search range; f must change sign."""
    try:
        return math.exp(brentq(f, _LOG_LO, _LOG_HI, xtol=_XTOL))
    except ValueError:
        raise ValueError(_TOO_LARGE) from None


def _mle(stage, count, theta, factors):
    """Maximum-likelihood EPG of a record at the parameter set theta."""
    r_c, k_c, r_s, k_s, p = theta
    f1, f2, f3 = factors
    if stage == 0:
        return 0.0
    if stage == 1:
        return f2 * count / (p * r_c)
    if stage == 2:
        return f2 * count / r_c
    a, b = r_c / f2, r_s / f3

    def score(x):
        lam = math.exp(x)
        chamber = a if math.isinf(k_c) else a * k_c / (k_c + a * lam)
        slide = b if math.isinf(k_s) else (count + k_s) * b / (k_s + b * lam)
        return -chamber + count / lam - slide

    return _root(score)


# ---------------------------------------------------------------- interval
# The records are ordered by their point estimate T(R) at the parameter set
# theta; records whose estimates agree to _TIE_TOL (relative) are one outcome.
# With x = T(r0) of the observed record, U(lam) = P(T >= x) and
# D(lam) = P(T <= x) (ties in both), the interval is the hull of
# A = {lam : U(lam) > t and D(lam) > t}.
#
# Validity: for any random variable T with S(x) = P(T >= x), P(S(T) <= t) <= t.
# Hence at the true lam0 the events U_R(lam0) <= t and D_R(lam0) <= t have
# probability at most t each, lam0 is outside A(R) with probability at most 2t,
# and the coverage is >= 1 - 2t for every lam0, whatever the shape of U and D
# in lam. No monotonicity is assumed: the acceptance set is scanned on a grid
# and its hull taken (the hull only enlarges it). When U and D are monotone,
# as in every case checked, the hull is the root solution of U = t and D = t.
# A is never empty: where U = D, U + D = 1 + P(T = x) >= 1.

def _thresholds(stage, count, x, theta, factors):
    """(g_up, g_dn, c_up, c_dn, s_up, s_dn): within each stage the records with
    estimate >= x are the counts >= *_up and those with estimate <= x the
    counts <= *_dn (s_dn = 0: only the negative record in stage 3).

    T increases with the count inside a stage: (1, g) has T = g f2 / (p rC),
    (2, c) T = c f2 / rC and (3, s) T >= x iff s >= s_x with
    s_x = x (b + chamber(x) (1 + b x / kS)) (the log-likelihood is strictly
    concave and its derivative at x is linear in s). The observed stage uses
    its exact count; the other stages use the tie tolerance."""
    r_c, k_c, r_s, k_s, p = theta
    f2, f3 = factors[1], factors[2]
    a, b = r_c / f2, r_s / f3
    chamber = a if math.isinf(k_c) else a * k_c / (k_c + a * x)
    q1 = x * p * a
    q2 = x * a
    q3 = x * (b + chamber) if math.isinf(k_s) else x * (b + chamber * (1 + b * x / k_s))
    lo, hi = 1 - _TIE_TOL, 1 + _TIE_TOL
    g_up, g_dn = max(1, math.ceil(q1 * lo)), math.floor(q1 * hi)
    c_up, c_dn = max(1, math.ceil(q2 * lo)), math.floor(q2 * hi)
    s_up, s_dn = max(1, math.ceil(q3 * lo)), max(0, math.floor(q3 * hi))
    if stage == 1:
        g_up = g_dn = count
    elif stage == 2:
        c_up = c_dn = count
    else:
        s_up = s_dn = count
    return g_up, g_dn, c_up, c_dn, s_up, s_dn


def _upper_tail(lam, theta, factors, thresholds):
    """U = P(G >= g_up) + P(G = 0, C >= c_up) + P(C = 0) P(S >= s_up) at the
    true EPG values `lam` (array)."""
    r_c, k_c, r_s, k_s, p = theta
    g_up, _, c_up, _, s_up, _ = thresholds
    m_c, m_s = r_c * lam / factors[1], r_s * lam / factors[2]
    c0 = np.exp(_log_pgf0(m_c, k_c, 1.0))
    return (_nb_sf(g_up - 1, p * m_c, k_c) + _z_sf(c_up - 1, m_c, k_c, p)
            + c0 * _nb_sf(s_up - 1, m_s, k_s))


def _lower_tail(lam, theta, factors, thresholds):
    """D = P(C = 0) P(S <= s_dn) + P(1 <= G <= g_dn) + P(G = 0, 1 <= C <= c_dn)
    at the true EPG values `lam` (array)."""
    r_c, k_c, r_s, k_s, p = theta
    _, g_dn, _, c_dn, _, s_dn = thresholds
    m_c, m_s = r_c * lam / factors[1], r_s * lam / factors[2]
    lg0 = _log_pgf0(m_c, k_c, p)
    lc0 = _log_pgf0(m_c, k_c, 1.0)
    lower = np.exp(lc0) * _nb_cdf(s_dn, m_s, k_s)
    if g_dn >= 1:
        lower = lower + (-np.expm1(lg0) - _nb_sf(g_dn, p * m_c, k_c))
    if c_dn >= 1:
        # P(G = 0) - P(C = 0) written without overflow for large means
        lower = lower + (np.exp(lg0) * -np.expm1(lc0 - lg0) - _z_sf(c_dn, m_c, k_c, p))
    return lower


def _hull(stage, count, theta, factors, tail):
    """(lower, upper) of a positive record at one parameter set: the hull of
    the acceptance set, scanned on a log grid and refined with brentq."""
    x = _mle(stage, count, theta, factors)
    centre = math.log(x)
    if centre > _LOG_HI:
        raise ValueError(_TOO_LARGE)
    thresholds = _thresholds(stage, count, x, theta, factors)

    def accepted(u):
        """Indices of the grid points u (log lam) with U > tail and D > tail;
        D is evaluated only where U > tail."""
        lam = np.exp(u)
        ok = np.flatnonzero(_upper_tail(lam, theta, factors, thresholds) > tail)
        return ok[_lower_tail(lam[ok], theta, factors, thresholds) > tail]

    def scalar(v):
        lam = np.array([math.exp(v)])
        return float(min(_upper_tail(lam, theta, factors, thresholds)[0],
                         _lower_tail(lam, theta, factors, thresholds)[0]) - tail)

    width = _HALF_WIDTH
    while True:
        u_lo, u_hi = max(centre - width, _LOG_LO), min(centre + width, _LOG_HI)
        u = np.linspace(u_lo, u_hi, _GRID_POINTS)
        inside = accepted(u)
        if inside.size:
            i0, i1 = int(inside[0]), int(inside[-1])
            # the window must contain the set unless it is already clipped there
            if (i0 > 0 or u_lo == _LOG_LO) and (i1 < _GRID_POINTS - 1 or u_hi == _LOG_HI):
                break
        if u_lo == _LOG_LO and u_hi == _LOG_HI:
            raise ValueError(_TOO_LARGE)
        width *= 2
    if i1 == _GRID_POINTS - 1:
        raise ValueError(_TOO_LARGE)
    # the margin min(U, D) - tail is <= 0 at the outer end of each cell and
    # > 0 at the inner end
    low = 0.0 if i0 == 0 else math.exp(brentq(scalar, u[i0 - 1], u[i0], xtol=_XTOL))
    high = math.exp(brentq(scalar, u[i1], u[i1 + 1], xtol=_XTOL))
    return low, high


def _negative_upper(theta, factors, tail):
    """Upper limit of the negative record: P(C=0) P(S=0) = tail."""
    r_c, k_c, r_s, k_s, _ = theta
    f2, f3 = factors[1], factors[2]

    def f(x):
        lam = math.exp(x)
        return math.exp(_log_pgf0(r_c * lam / f2, k_c, 1.0)
                        + _log_pgf0(r_s * lam / f3, k_s, 1.0)) - tail
    return _root(f)


@lru_cache(maxsize=None)
def _limits(protocol, stage, count, conf):
    """(estimate, lower, upper) of a normalised record, cached."""
    factors = protocol.factors
    est = _mle(stage, count, _point_theta(protocol), factors)
    alpha = 1.0 - conf
    if protocol.has_ranges:
        tail = alpha / 4
        thetas = _corner_thetas(protocol, 1 - alpha / 2)
    else:
        tail = alpha / 2
        thetas = [_point_theta(protocol)]
    if stage == 0:
        limits = [(0.0, _negative_upper(th, factors, tail)) for th in thetas]
    else:
        limits = [_hull(stage, count, th, factors, tail) for th in thetas]
    lows, highs = zip(*limits)
    # defensive only: the construction already contains the estimate in every
    # checked case; this line can only enlarge the interval
    return est, min(min(lows), est), max(max(highs), est)


# ---------------------------------------------------------------- records
def _check_count(count):
    if isinstance(count, (bool, np.bool_)):
        raise ValueError("count must be a non-negative integer")
    if _is_integer(count):
        n = int(count)
    elif isinstance(count, (float, np.floating)) and math.isfinite(count) \
            and count == int(count):
        n = int(count)
    else:
        raise ValueError("count must be a non-negative integer")
    if n < 0:
        raise ValueError("count must be a non-negative integer")
    return n


def _normalise_record(protocol, stage, count):
    """(stage number, count) with the negative record as (0, 0)."""
    s = protocol.stage_number(stage)
    n = _check_count(count)
    if s == 0:
        if n != 0:
            raise ValueError("a negative record has count 0")
    elif n == 0:
        if s == 3:
            return 0, 0
        raise ValueError("a record stopping at stage 1 or 2 has at least one egg")
    return s, n


@dataclass(frozen=True)
class SequentialResult:
    """Result of `sequential_epg`.

    stage 0 is a negative record (label "negative"); `recorded_epg` is
    count x nominal factor of the stage (0 for a negative record); `epg` is
    the point estimate; `p` the point value of p that was used;
    `parameter_uncertainty` is True when profile percentile ranges entered
    the interval. The limits satisfy ci_low <= epg <= ci_high. `method`
    names the interval construction ("exact, estimate order", see
    `sequential_epg`).
    """
    stage: int
    label: str
    count: int
    recorded_epg: float
    epg: float
    ci_low: float
    ci_high: float
    conf: float
    p: float
    parameter_uncertainty: bool
    method: str = _METHOD


def sequential_epg(stage: StageLike, count: int, protocol: SequentialProtocol,
                   conf: float = 0.95) -> SequentialResult:
    """EPG estimate and exact confidence interval of one sample from its record.

    Arguments
    ---------
    stage : 1, 2, 3, a stage label, or 0 / "negative" (see
        `SequentialProtocol.stage_number`).
    count : number of eggs counted at that stage (non-negative integer). A
        negative record is stage 0 or "negative" with count 0, or stage 3 with
        count 0. Stage 1 or 2 with count 0, and stage 0 with count > 0, are
        errors: a record stopping at stage 1 or 2 has at least one egg.
    protocol : the `SequentialProtocol`.
    conf : confidence level, 0 < conf < 1. With a protocol that has ranges
        only the levels stored in the profiles are supported (for the built-in
        profiles 0.90, 0.95 and 0.975).

    Returns a `SequentialResult`. Raises ValueError for invalid input, an
    unsupported level, or a count too large for the search range.

    Method. The point estimate is the maximum-likelihood EPG: for (1, g)
    f2*g / (p*rC) (g*f1/rG when p is derived), for (2, c) f2*c / rC, and for
    (3, s) the maximiser of the strictly concave log P(C=0) P(S=s). The records
    of all stages are ordered by their point estimate (the negative record has
    estimate 0); records whose estimates agree to 1e-9 (relative), for example
    (1, 3) and (2, 10) of the nominal protocol, are one outcome. With x the
    estimate of the observed record, the interval is the set of true EPG
    values lam at which both tail probabilities P(estimate >= x) and
    P(estimate <= x) exceed the tail level, taken as its hull (lowest to
    highest such lam). The set is found on a grid of log(lam) and its ends are
    refined by root finding, so the result does not rely on the tails being
    monotone in lam.

    Properties.

    1. "Exact" means: with known parameters the coverage is at least `conf`
       for every true EPG, as a probability over the distribution of the
       record (over all stages together). It is not a guarantee conditional on
       the stage reached: a stage that is a small share of the samples at a
       given EPG (below about alpha/2) can be covered much less often than
       `conf`; stages with a share of 10% or more were covered in at least
       about 60% of cases in the checked cases (A. suum / pig, T. canis / dog
       and the nominal protocol, conf 0.90 to 0.975, 2 to 800 EPG). The
       intervals are conservative.
    2. For a stage-1 record without ranges the limits are close to, and never
       above, those of `negative_binomial_interval(g, kC, conf)` multiplied by
       f1/rG when p is derived: both limits are at most that closed form and
       within about 1% of it for g >= 3 (up to about 10% on the upper limit
       for g = 1).
    3. The lower limit of a stage-2 record increases with the count c (the
       estimate order, not the probability mass of stage 1, governs it).
    4. With ranges the sampling error and the parameter uncertainty each get
       half of 1 - conf: the tails are alpha/4 and the corner sets of the
       parameter rectangle at level 1 - alpha/2 are searched for the smallest
       lower and the largest upper limit. The corners are consistent: with a
       derived p, p is computed at each (rG, rC) corner; an explicit p stays
       fixed. Coverage is at least (1 + conf)/2 when the true parameters are a
       corner of the rectangle and was at least conf in all checked cases
       inside it (approximate for several parameters, as elsewhere in the
       package). The interval is then wider than with known parameters: the
       mean width over the records at 10 to 800 EPG by a factor of about 1.5
       to 2 for A. suum / pig and about 2.4 to 3.1 for T. canis / dog, single
       records varying more (it depends on the parameter ranges of the
       profiles).
    5. The negative interval is [0, upper], the upper limit solving
       P(C=0) P(S=0) = tail.

    The estimate lies inside the interval (ci_low <= epg <= ci_high).
    """
    _check_protocol(protocol)
    conf = _check_conf(conf)
    s, n = _normalise_record(protocol, stage, count)
    est, low, high = _limits(protocol, s, n, conf)
    recorded = n * protocol.factors[s - 1] if s else 0.0
    return SequentialResult(stage=s, label=protocol.stage_label(s), count=n,
                            recorded_epg=float(recorded), epg=float(est),
                            ci_low=float(low), ci_high=float(high), conf=conf, p=protocol.p,
                            parameter_uncertainty=protocol.has_ranges)


# ---------------------------------------------------------------- detection limits
def protocol_lod(protocol: SequentialProtocol,
                 conf: float = 0.95) -> dict[str, tuple[float, float, float]]:
    """LOD50 and LOD95 of the whole protocol.

    The EPG at which the record is positive with probability q (0.5, 0.95):
    1 - P(C=0) P(S=0) = q, i.e. -(log P(C=0) + log P(S=0)) = -log(1 - q).
    Returns {"lod50": (estimate, low, high), "lod95": (...)}, the same shape as
    `MethodProfile.limits`. The estimate uses the point parameters; with ranges
    low and high are the minimum and maximum over the corners of
    (rC, kC, rS, kS) at percentile level `conf`, as `MethodProfile.lod` does,
    without ranges low = high = estimate. p does not enter (the grids are
    part of the chamber).

    This is the count-model value, not the fitted detection curve of a single
    profile, and it is smaller than the LOD of the chamber alone. Raises
    ValueError for conf outside (0, 1) or, with ranges, a level whose
    percentiles are not stored (for the built-in profiles 0.95, 0.975 and
    0.9875).
    """
    _check_protocol(protocol)
    conf = _check_conf(conf)
    f2, f3 = protocol.factors[1], protocol.factors[2]

    def lod(q, r_c, k_c, r_s, k_s):
        target = -math.log1p(-q)

        def f(x):
            lam = math.exp(x)
            return -(_log_pgf0(r_c * lam / f2, k_c, 1.0)
                     + _log_pgf0(r_s * lam / f3, k_s, 1.0)) - target
        return _root(f)

    point = _point_theta(protocol)[:4]
    if protocol.has_ranges:
        (rc_lo, rc_hi), (kc_lo, kc_hi) = protocol._ends(1, conf)
        (rs_lo, rs_hi), (ks_lo, ks_hi) = protocol._ends(2, conf)
        corners = list(dict.fromkeys(itertools.product((rc_lo, rc_hi), (kc_lo, kc_hi),
                                                       (rs_lo, rs_hi), (ks_lo, ks_hi))))
    else:
        corners = [point]
    out = {}
    for name, q in (("lod50", 0.5), ("lod95", 0.95)):
        est = lod(q, *point)
        values = [lod(q, *c) for c in corners]
        out[name] = (est, min(min(values), est), max(max(values), est))
    return out


# ---------------------------------------------------------------- helper probabilities
def _epg_array(epg):
    """(array, is_scalar) of validated EPG values."""
    try:
        arr = np.asarray(epg, dtype=float)
    except (TypeError, ValueError):
        raise ValueError("epg must be a number or an array of numbers") from None
    if isinstance(epg, (bool, np.bool_)) or arr.ndim > 1:
        raise ValueError("epg must be a scalar or a one-dimensional array")
    if not np.all(np.isfinite(arr)) or np.any(arr < 0):
        raise ValueError("epg must be finite and non-negative")
    return arr, arr.ndim == 0


def _out(values, scalar):
    return float(values) if scalar else np.asarray(values, dtype=float)


def _log_zeros(epg, protocol):
    """(log P(G=0), log P(C=0), log P(S=0)) at the point parameters."""
    r_c, k_c, r_s, k_s, p = _point_theta(protocol)
    f2, f3 = protocol.factors[1], protocol.factors[2]
    m_c = r_c * epg / f2
    m_s = r_s * epg / f3
    return _log_pgf0(m_c, k_c, p), _log_pgf0(m_c, k_c, 1.0), _log_pgf0(m_s, k_s, 1.0)


def stage_probabilities(epg: ArrayLike,
                        protocol: SequentialProtocol) -> dict[str, FloatOrArray]:
    """Probability of each outcome at true EPG `epg` (scalar or 1-D array).

    Keys "stage_1", "stage_2", "stage_3" and "negative" (the record stops at
    that stage / is negative); they sum to 1. With P1 = 1 - P(G=0),
    P2 = P(G=0) - P(C=0), P3 = P(C=0)(1 - P(S=0)), Pneg = P(C=0)P(S=0).
    Scalar input gives floats, array input numpy arrays. ValueError for
    invalid epg.
    """
    _check_protocol(protocol)
    arr, scalar = _epg_array(epg)
    lg0, lc0, ls0 = _log_zeros(arr, protocol)
    values = {"stage_1": -np.expm1(lg0),
              "stage_2": np.exp(lc0) * np.expm1(lg0 - lc0),
              "stage_3": np.exp(lc0) * -np.expm1(ls0),
              "negative": np.exp(lc0 + ls0)}
    return {key: _out(v, scalar) for key, v in values.items()}


def protocol_detection(epg: ArrayLike, protocol: SequentialProtocol) -> FloatOrArray:
    """Probability that the record is positive, 1 - P(C=0) P(S=0).

    The grids are part of the chamber, so the result does not depend on p.
    Scalar or 1-D array input."""
    _check_protocol(protocol)
    arr, scalar = _epg_array(epg)
    _, lc0, ls0 = _log_zeros(arr, protocol)
    return _out(-np.expm1(lc0 + ls0), scalar)


def stage_detection(epg: ArrayLike,
                    protocol: SequentialProtocol) -> dict[str, FloatOrArray]:
    """Stand-alone detection of each stage, P(count >= 1) of its own profile,
    keyed by `protocol.labels` (equals `MethodProfile.tail(1, epg)`).

    For the grids this is the profile's own count model (its own k) and
    differs slightly from the nested stage-1 probability
    `stage_probabilities(...)["stage_1"]`."""
    _check_protocol(protocol)
    arr, scalar = _epg_array(epg)
    out = {}
    for label, q in zip(protocol.labels, protocol.profiles):
        lg = _log_pgf0(q.recovery * arr / q.factor, q.k, 1.0)
        out[label] = _out(-np.expm1(lg), scalar)
    return out


def expected_recorded_epg(epg: ArrayLike, protocol: SequentialProtocol) -> FloatOrArray:
    """Expectation of the stored value `count x factor` (negative = 0) at true
    EPG `epg`.

    E = f1 p mC + f2 mC (1 - p) P(G=0) / (1 + p mC / kC) + f3 mS P(C=0)
    (the denominator is 1 for infinite kC): the expectations of f1 G,
    f2 C 1{G=0} and f3 S 1{C=0}. Stopping at the first positive stage biases
    this value, unlike the likelihood. Scalar or 1-D array input."""
    _check_protocol(protocol)
    arr, scalar = _epg_array(epg)
    r_c, k_c, r_s, k_s, p = _point_theta(protocol)
    f1, f2, f3 = protocol.factors
    m_c, m_s = r_c * arr / f2, r_s * arr / f3
    lg0, lc0, _ = _log_zeros(arr, protocol)
    denominator = 1.0 if math.isinf(k_c) else 1.0 + p * m_c / k_c
    value = (f1 * p * m_c + f2 * m_c * (1 - p) * np.exp(lg0) / denominator
             + f3 * m_s * np.exp(lc0))
    return _out(value, scalar)


def recorded_epg_bias(epg: ArrayLike, protocol: SequentialProtocol) -> FloatOrArray:
    """Relative bias of the stored value, E[count x factor] / epg - 1.
    Every `epg` must be positive."""
    _check_protocol(protocol)
    arr, scalar = _epg_array(epg)
    if np.any(arr <= 0):
        raise ValueError("epg must be positive")
    return _out(np.asarray(expected_recorded_epg(arr, protocol)) / arr - 1.0, scalar)


def _log_likelihood(stage, count, lam, protocol):
    """Log-likelihood of a normalised record at the point parameters; `lam`
    is a 1-D array."""
    r_c, k_c, r_s, k_s, p = _point_theta(protocol)
    f2, f3 = protocol.factors[1], protocol.factors[2]
    m_c, m_s = r_c * lam / f2, r_s * lam / f3
    lc0 = _log_pgf0(m_c, k_c, 1.0)
    ls0 = _log_pgf0(m_s, k_s, 1.0)

    def logpmf(c, m, k):
        if math.isinf(k):
            return poisson.logpmf(c, m)
        return nbinom.logpmf(c, k, k / (k + m))

    with np.errstate(divide="ignore", invalid="ignore"):
        if stage == 0:
            return lc0 + ls0
        if stage == 3:
            return lc0 + logpmf(count, m_s, k_s)
        if stage == 2:
            return logpmf(count, m_c, k_c) + count * math.log1p(-p)
        return logpmf(count, p * m_c, k_c)


def record_likelihood(stage: StageLike, count: int, epg: ArrayLike,
                      protocol: SequentialProtocol) -> FloatOrArray:
    """Likelihood of a record at true EPG `epg` (scalar or 1-D array), with the
    point parameters: P(G=g) for (1, g), P(C=c)(1-p)^c for (2, c),
    P(C=0)P(S=s) for (3, s) and P(C=0)P(S=0) for a negative record (stage 0, or
    stage 3 with count 0). Same rules for `stage` and `count` as
    `sequential_epg`; a likelihood is 1 at epg = 0 for a negative record. This
    is the primitive for herd-level analysis."""
    _check_protocol(protocol)
    s, n = _normalise_record(protocol, stage, count)
    arr, scalar = _epg_array(epg)
    return _out(np.exp(_log_likelihood(s, n, arr, protocol)), scalar)


# ---------------------------------------------------------------- reconstruction and check
@dataclass(frozen=True)
class RecordCandidate:
    """One reading of a recorded value: stage 0 (negative) or stage 1..3 with a
    count. `epg_hat` is the MLE of the true EPG for this reading,
    `max_log_likelihood` the log probability of the record there, `weight` the
    normalised likelihood weight among the candidates, `p_earlier_empty` the
    probability that all earlier stages were empty (1 for stage 1, (1-p)^c for
    stage 2 and the plug-in P(C=0) for stage 3), and `p_grids_zero` equals
    (1-p)^c for stage 2 and is None otherwise."""
    stage: int
    label: str
    count: int
    factor: float
    epg_hat: float
    max_log_likelihood: float
    weight: float
    p_earlier_empty: float
    p_grids_zero: float | None


@dataclass(frozen=True)
class RecordCheck:
    """Result of `check_record`. `flags` is a subset of "not_a_multiple",
    "stage_mismatch", "implausible", "ambiguous"; `ok` is True when none of the
    first three is set."""
    value: float
    stage_given: int | None
    candidates: tuple[RecordCandidate, ...]
    best: RecordCandidate | None
    flags: tuple[str, ...]
    alpha: float
    p: float

    @property
    def ok(self) -> bool:
        return not any(f in self.flags for f in ("not_a_multiple", "stage_mismatch",
                                                 "implausible"))


def _candidate(protocol, stage, count):
    theta = _point_theta(protocol)
    factors = protocol.factors
    est = _mle(stage, count, theta, factors)
    maxll = 0.0 if stage == 0 else float(_log_likelihood(stage, count, np.array([est]),
                                                         protocol)[0])
    p = protocol.p
    if stage == 2:
        empty, grids = (1 - p) ** count, (1 - p) ** count
    elif stage == 3:
        m_c = theta[0] * est / factors[1]
        empty, grids = float(np.exp(_log_pgf0(m_c, theta[1], 1.0))), None
    else:
        empty, grids = 1.0, None
    return RecordCandidate(stage=stage, label=protocol.stage_label(stage), count=count,
                           factor=factors[stage - 1] if stage else 0.0, epg_hat=float(est),
                           max_log_likelihood=maxll, weight=0.0, p_earlier_empty=float(empty),
                           p_grids_zero=grids)


def check_record(value: float, protocol: SequentialProtocol,
                 stage: StageLike | None = None, alpha: float = DEFAULT_ALPHA) -> RecordCheck:
    """Consistency check of a recorded value `count x factor`.

    Lists the readings (stage, count) that can produce `value`, weighs them by
    their maximal likelihood (the profile-likelihood rule: no prior over the
    true EPG, ties resolved to the lower stage) and sets flags.

    Arguments: `value` a finite real >= 0; `protocol`; `stage` the recorded
    stage if known (None = not recorded; designations as in
    `SequentialProtocol.stage_number`, 0 allowed); `alpha` the plausibility
    threshold, 0 < alpha < 1.

    Flags: "not_a_multiple" (no stage factor divides the value, stage not
    given), "stage_mismatch" (no reading for the given stage, including a
    nonzero value with stage 0 and zero with stage 1 or 2), "implausible" (the
    best reading needs P(earlier stages empty) < alpha, e.g. many eggs in the
    chamber with empty grids, P = (1 - p)^c), "ambiguous" (at least two
    readings and the best has weight < AMBIGUITY_WEIGHT).

    p comes from the protocol, derived or explicit: pass a protocol with an
    explicit p for sensitivity (for example 0.3 or 0.2). A flagged value is
    either a recording error or a different method. "implausible" is a
    screening threshold, not a test with a controlled error rate.
    """
    _check_protocol(protocol)
    if not _is_real(value) or not math.isfinite(value) or value < 0:
        raise ValueError("value must be a finite number >= 0")
    value = float(value)
    if not _is_real(alpha) or not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1")
    s = protocol.stage_number(stage, allow_unknown=True)

    pairs = []
    if value == 0:
        if s not in (1, 2):
            pairs.append((0, 0))
    elif s != 0:
        for j in ((1, 2, 3) if s is None else (s,)):
            n = value / protocol.factors[j - 1]
            if abs(n - round(n)) <= _MULTIPLE_TOL * max(1.0, n) and round(n) >= 1:
                pairs.append((j, int(round(n))))

    found = [_candidate(protocol, j, n) for j, n in pairs]
    if found:
        ll = np.array([c.max_log_likelihood for c in found])
        top = ll.max()
        w = np.exp(ll - top) if np.isfinite(top) else np.ones(len(found))
        w = w / w.sum()
        found = [replace(c, weight=float(x)) for c, x in zip(found, w)]
    found.sort(key=lambda c: (-round(c.weight, 12), c.stage))

    best = found[0] if found else None
    flags = []
    if best is None:
        flags.append("not_a_multiple" if s is None else "stage_mismatch")
    else:
        if best.p_earlier_empty < alpha:
            flags.append("implausible")
        if len(found) >= 2 and best.weight < AMBIGUITY_WEIGHT:
            flags.append("ambiguous")
    return RecordCheck(value=value, stage_given=s, candidates=tuple(found), best=best,
                       flags=tuple(flags), alpha=float(alpha), p=protocol.p)


def reconstruct_record(value: float, protocol: SequentialProtocol) -> RecordCandidate | None:
    """Most likely (stage, count) behind a recorded value, or None when the
    value is no multiple of any stage factor; `check_record(value,
    protocol).best`. Ambiguous values (150 = 3 x 50 = 10 x 15) are resolved by
    likelihood."""
    return check_record(value, protocol).best
