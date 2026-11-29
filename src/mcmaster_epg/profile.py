"""Method profiles: what the calculations need to know about one McMaster
procedure.

* factor:    multiplication factor of one reading (EPG per egg counted)
* recovery:  fraction of the eggs in the sample that end up in the counted
             volume (1 = the nominal method, no egg loss)
* k:         dispersion of counts between independently prepared samples;
             counts are negative binomial with variance mean + mean**2 / k
             (k = inf: Poisson)
* percentiles of recovery and k, describing their uncertainty
* optionally the spiked-sample results: the share of positive samples at
  each level (detection curve) and, for calibrated profiles, the raw counts

A profile comes from one of three sources:

* built in: the combinations validated by Kochanowski et al. (2013),
  `builtin_profile`;
* entered by hand, for example from a published validation of another
  procedure: `manual_profile`;
* calibrated from one's own spiked samples: `calibrate.calibrate`.

Profiles are saved and read as JSON (`save_profile`, `load_profile`).
"""

from dataclasses import asdict, dataclass
from functools import lru_cache
import json
import math

from scipy.stats import nbinom, norm, poisson

from . import validation_data as vd
from .count_model_ci import COUNT_MODEL_BOOTSTRAP, COUNT_MODEL_PERCENTILES
from .counts import fitted_counts
from .detection import fit_curve
from .factors import EMPIRICAL_WHOLE_CHAMBER_FACTORS, PUBLISHED_REGRESSIONS, raynaud_factor

FORMAT_VERSION = 1

#: percentile levels stored for manual and calibrated profiles
PERCENTILES = (0.625, 1.25, 2.5, 5.0, 95.0, 97.5, 98.75, 99.375)


@dataclass(frozen=True)
class MethodProfile:
    factor: float
    recovery: float = 1.0
    k: float = math.inf
    percentiles: tuple = ()
    recovery_q: tuple = ()
    k_q: tuple = ()
    # spiked samples for the detection curve: (levels, positives, replicates)
    detection: tuple = None
    # raw calibration data (levels, counts); when present, detection limits
    # come from the count model fitted to them
    counts_data: tuple = None
    # factor for the corrected EPG of one sample, if not factor / recovery
    corrected_factor: float = None
    # None: no correction (nominal method)
    correction_source: str = None
    quantitative_range: tuple = None
    published_lod: float = None
    # highest spiking level; detection limits above it are extrapolated
    max_level: float = None
    name: str = ""
    source: str = "nominal"
    variant: str = None
    species: str = None
    matrix: str = None

    def __post_init__(self):
        if not self.factor > 0:
            raise ValueError("factor must be positive")
        if not self.recovery > 0:
            raise ValueError("recovery must be positive")
        if not self.k > 0:
            raise ValueError("k must be positive")
        if not (len(self.percentiles) == len(self.recovery_q) == len(self.k_q)):
            raise ValueError("percentiles, recovery_q and k_q must have the same length")

    # ------------------------------------------------------------ parameters
    @property
    def has_ranges(self):
        """True when the uncertainty of recovery and k is known."""
        return bool(self.percentiles)

    @property
    def has_correction(self):
        return self.correction_source is not None

    @property
    def effective_factor(self):
        """Factor of the corrected EPG of one sample."""
        return self.corrected_factor if self.corrected_factor else self.factor / self.recovery

    def ranges(self, level):
        """Recovery and k at the two-sided percentile level `level` (each
        parameter separately)."""
        if not self.has_ranges:
            return (self.recovery, self.recovery), (self.k, self.k)
        q = round(100 * (1 - level) / 2, 4)
        if q not in self.percentiles or 100 - q not in self.percentiles:
            raise ValueError(f"no percentiles for level {level}; available: "
                             f"{[round(100 - 2 * p, 2) for p in self.percentiles if p < 50]}%")
        i, j = self.percentiles.index(q), self.percentiles.index(100 - q)
        return (self.recovery_q[i], self.recovery_q[j]), (self.k_q[i], self.k_q[j])

    def tail(self, c, epg, recovery=None, k=None):
        """P(count >= c) at true EPG `epg`."""
        r = self.recovery if recovery is None else recovery
        k = self.k if k is None else k
        mu = r * epg / self.factor
        if c <= 0:
            return 1.0
        if mu == 0:
            return 0.0
        if math.isinf(k):
            return float(poisson.sf(c - 1, mu))
        return float(nbinom.sf(c - 1, k, k / (k + mu)))

    def tail_range(self, c, epg, level):
        """Smallest and largest P(count >= c) over the parameter rectangle.
        The tail rises with recovery; in k it can go either way, so both
        ends of k are evaluated."""
        (r_lo, r_hi), (k_lo, k_hi) = self.ranges(level)
        values = [self.tail(c, epg, r, k) for r in (r_lo, r_hi) for k in (k_lo, k_hi)]
        return min(values), max(values)

    # ------------------------------------------------------------ detection
    def curve(self):
        """Detection curve fitted to the spiked samples, or None."""
        if self.detection is None:
            return None
        return _curve(self.detection)

    def limits(self, conf=0.95):
        """{'lod50': (estimate, low, high), 'lod95': (...)}; None when the
        profile cannot give detection limits (nominal method, or a built-in
        combination that was not validated)."""
        return {name: self.lod(p, conf) for name, p in (("lod50", 0.5), ("lod95", 0.95))} \
            if self.gives_limits else None

    @property
    def gives_limits(self):
        return (self.detection is not None or self.counts_data is not None
                or self.source in ("manual", "calibrated"))

    @property
    def lod_source(self):
        if self.counts_data is not None:
            return "count model fitted to spiked samples"
        if self.curve() is not None:
            return "curve fitted to spiked samples"
        return "count model"

    def lod(self, p=0.5, conf=0.95):
        """EPG detected with probability p in one examination, with an
        interval: from the count model fitted to the raw calibration data
        (profile likelihood), else from the curve fitted to the share of
        positive samples, else from the entered recovery and k."""
        if self.counts_data is not None:
            from .calibrate import count_model_lod
            return count_model_lod(self.counts_data, self.factor, p, conf)
        curve = self.curve()
        if curve is not None:
            return (curve.lod(p),) + curve.lod_ci(p, conf)
        est = model_lod(p, self.factor, self.recovery, self.k)
        if not self.has_ranges:
            return est, est, est
        (r_lo, r_hi), (k_lo, k_hi) = self.ranges(conf)
        values = [model_lod(p, self.factor, r, k) for r in (r_lo, r_hi) for k in (k_lo, k_hi)]
        return est, min(values), max(values)

    def extrapolated(self, epg):
        return self.max_level is not None and epg > self.max_level

    # ------------------------------------------------------------ output
    def describe(self):
        k = "none (Poisson)" if math.isinf(self.k) else f"{self.k:.3g}"
        text = f"{self.name or self.source}: factor {self.factor:g}, recovery {self.recovery:.3g}"
        if self.has_ranges:
            (lo, hi), (k_lo, k_hi) = self.ranges(0.95)
            text += f" (95% range {lo:.3g} to {hi:.3g})"
            k += f" (95% range {k_lo:.3g} to {'inf' if math.isinf(k_hi) else f'{k_hi:.3g}'})"
        return text + f", dispersion k {k}"


@lru_cache(maxsize=None)
def _curve(detection):
    levels, positives, n = detection
    try:
        return fit_curve(levels, positives, n)
    except ValueError:
        return None


def model_lod(p, factor, recovery=1.0, k=math.inf):
    """EPG at which P(count >= 1) = p under the count model."""
    if not 0 < p < 1:
        raise ValueError("p must be between 0 and 1")
    if math.isinf(k):
        mu = -math.log1p(-p)
    else:
        mu = k * ((1 - p) ** (-1 / k) - 1)
    return mu * factor / recovery


# ---------------------------------------------------------------- sources
def nominal_profile(factor, name="", variant=None):
    """The nominal method: no egg loss, Poisson counts."""
    return MethodProfile(factor=float(factor), name=name or f"nominal, factor {factor:g}",
                         source="nominal", variant=variant)


def _lognormal_percentiles(est, low, high, levels):
    """Percentiles of a positive parameter from its estimate and a 95%
    interval, assuming a (possibly asymmetric) normal distribution of its
    logarithm. An infinite upper limit gives infinite upper percentiles."""
    if math.isinf(est):
        raise ValueError("the estimate must be finite")
    z95 = norm.ppf(0.975)
    out = []
    for q in levels:
        z = norm.ppf(q / 100)
        if z < 0:
            s = (math.log(est) - math.log(low)) / z95
        else:
            s = math.inf if math.isinf(high) else (math.log(high) - math.log(est)) / z95
        out.append(math.inf if math.isinf(s) else math.exp(math.log(est) + z * s))
    return tuple(out)


def manual_profile(factor, recovery=1.0, k=math.inf, recovery_ci=None, k_ci=None, name="",
                   max_level=None):
    """Profile from parameters entered by hand (for example from a published
    validation of another procedure). recovery_ci and k_ci are 95% intervals;
    other percentiles are derived assuming a normal distribution of the
    logarithm. Without intervals the parameters are treated as known."""
    for label, est, ci in (("recovery", recovery, recovery_ci), ("k", k, k_ci)):
        if ci is not None:
            lo, hi = ci
            if not (0 < lo <= est <= hi):
                raise ValueError(f"{label} interval must contain the estimate and be positive")
    if k_ci is not None and math.isinf(k) and math.isinf(k_ci[0]):
        k_ci = None
    pct, r_q, k_q = (), (), ()
    if recovery_ci is not None or k_ci is not None:
        pct = PERCENTILES
        r_q = (_lognormal_percentiles(recovery, *recovery_ci, pct) if recovery_ci
               else (recovery,) * len(pct))
        if k_ci is None:
            k_q = (k,) * len(pct)
        elif math.isinf(k):
            # Poisson estimate with a finite lower limit: lower percentiles at
            # that limit, upper ones infinite
            k_q = tuple(k_ci[0] if q < 50 else math.inf for q in pct)
        else:
            k_q = _lognormal_percentiles(k, *k_ci, pct)
    return MethodProfile(factor=float(factor), recovery=float(recovery), k=float(k),
                         percentiles=pct, recovery_q=r_q, k_q=k_q,
                         correction_source="entered recovery", max_level=max_level,
                         name=name or "entered parameters", source="manual")


def builtin_profile(variant, species=None, matrix="dog", strict=True):
    """Profile of a combination validated by Kochanowski et al. (2013), or
    the nominal method when species is None. With strict=False, a
    combination that was not validated gives the published whole-chamber
    factor where one exists and no correction otherwise."""
    factor = raynaud_factor(variant)
    if species is None:
        return nominal_profile(factor, f"nominal, {variant.replace('_', ' ')}", variant)
    key = (species, matrix, variant)
    label = f"{species}, {matrix}, {variant.replace('_', ' ')} (Kochanowski et al. 2013)"
    if key in vd.PUBLISHED_LOD:
        fit = fitted_counts(*key)
        if variant == "whole_chamber":
            cf, src = EMPIRICAL_WHOLE_CHAMBER_FACTORS[species], "published factor"
        else:
            cf, src = factor / fit.recovery, "count model"
        reg = PUBLISHED_REGRESSIONS.get((species, matrix)) if variant == "whole_chamber" else None
        r_q, k_q = COUNT_MODEL_BOOTSTRAP[key]
        return MethodProfile(
            factor=factor, recovery=fit.recovery, k=fit.k,
            percentiles=COUNT_MODEL_PERCENTILES, recovery_q=tuple(r_q), k_q=tuple(k_q),
            detection=(tuple(vd.LEVELS), vd.positives(key), vd.N_REPLICATES),
            corrected_factor=cf, correction_source=src,
            quantitative_range=reg["range"] if reg else None,
            published_lod=vd.PUBLISHED_LOD[key], max_level=float(vd.LEVELS[-1]),
            name=label, source="built-in", variant=variant, species=species, matrix=matrix)
    if strict:
        raise ValueError(f"{species} in {matrix} faeces, {variant}, was not validated; "
                         "validated: ascaris_suum in dog or pig, the others in dog")
    if variant == "whole_chamber" and species in EMPIRICAL_WHOLE_CHAMBER_FACTORS:
        return MethodProfile(factor=factor,
                             corrected_factor=EMPIRICAL_WHOLE_CHAMBER_FACTORS[species],
                             correction_source="published factor", name=label + ", not validated",
                             source="built-in", variant=variant, species=species, matrix=matrix)
    return MethodProfile(factor=factor, name=label + ", not validated", source="built-in",
                         variant=variant, species=species, matrix=matrix)


# ---------------------------------------------------------------- JSON
def _enc(v):
    if isinstance(v, float) and math.isinf(v):
        return None
    if isinstance(v, (list, tuple)):
        return [_enc(x) for x in v]
    return v


def _dec_inf(v):
    return math.inf if v is None else float(v)


def to_dict(profile):
    d = {key: _enc(val) for key, val in asdict(profile).items()}
    d["format"] = "mcmaster-epg profile"
    d["format_version"] = FORMAT_VERSION
    return d


def from_dict(d):
    if d.get("format") != "mcmaster-epg profile":
        raise ValueError("not a mcmaster-epg profile")
    if d.get("format_version", 0) > FORMAT_VERSION:
        raise ValueError("profile written by a newer version of mcmaster-epg")
    fields = {k: v for k, v in d.items() if k not in ("format", "format_version")}
    fields["k"] = _dec_inf(fields.get("k"))
    for key in ("percentiles", "recovery_q"):
        fields[key] = tuple(float(x) for x in fields.get(key) or ())
    fields["k_q"] = tuple(_dec_inf(x) for x in fields.get("k_q") or ())
    if fields.get("detection") is not None:
        levels, positives, n = fields["detection"]
        n = int(n) if not isinstance(n, list) else tuple(int(x) for x in n)
        fields["detection"] = (tuple(float(x) for x in levels), tuple(int(x) for x in positives), n)
    if fields.get("counts_data") is not None:
        levels, counts = fields["counts_data"]
        fields["counts_data"] = (tuple(float(x) for x in levels), tuple(int(x) for x in counts))
    if fields.get("quantitative_range") is not None:
        fields["quantitative_range"] = tuple(fields["quantitative_range"])
    return MethodProfile(**fields)


def save_profile(profile, path):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(to_dict(profile), fh, indent=2)
        fh.write("\n")


def load_profile(path):
    with open(path, encoding="utf-8") as fh:
        return from_dict(json.load(fh))
