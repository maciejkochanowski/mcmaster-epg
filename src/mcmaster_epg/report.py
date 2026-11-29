"""One result record for one sample."""

import math

from . import validation_data as vd
from .epg import dispersion_test, estimate_epg
from .profile import builtin_profile

MAX_VALIDATED_LEVEL = vd.LEVELS[-1]


def corrected_factor(species, matrix, variant):
    """Recovery-corrected factor of a built-in combination and its source.

    Whole chamber: the factor published in the paper (46, 28 or 21).
    Other variants of a validated combination: nominal factor divided by the
    recovery of the count model fitted to the published count summaries.
    """
    p = builtin_profile(variant, species, matrix, strict=False)
    return (p.effective_factor, p.correction_source) if p.has_correction else (None, None)


def interpret(counts, variant, species=None, matrix="dog", conf=0.95):
    """`interpret_profile` with a built-in profile (the nominal method when
    species is None)."""
    return interpret_profile(counts, builtin_profile(variant, species, matrix, strict=False), conf)


def interpret_profile(counts, profile, conf=0.95):
    """Nominal EPG with its interval and, when the profile corrects for egg
    loss, the corrected EPG and the detection limits of the procedure."""
    nominal = estimate_epg(counts, profile.factor, conf)
    out = {
        "profile": profile.name,
        "variant": profile.variant,
        "species": profile.species,
        "matrix": profile.matrix if profile.species else None,
        "total_count": nominal.total_count,
        "readings": nominal.readings,
        "positive": nominal.total_count > 0,
        "factor_nominal": nominal.factor,
        # factor for the summed count: total_count * cf_total = epg_nominal
        # (the raw count and correction factor that eggCounts and the
        # WAAVP 2023 guideline work with)
        "cf_total": nominal.factor / nominal.readings,
        "epg_nominal": nominal.epg,
        "epg_nominal_ci": (nominal.ci_low, nominal.ci_high),
        "conf": conf,
    }
    if nominal.readings > 1:
        out["dispersion_index"], out["dispersion_p"] = dispersion_test(counts)
    if not profile.has_correction:
        return out

    corrected = estimate_epg(counts, profile.effective_factor, conf, profile.k)
    out["factor_corrected"] = profile.effective_factor
    out["correction_source"] = profile.correction_source
    out["dispersion_k"] = None if math.isinf(profile.k) else profile.k
    out["epg_corrected"] = corrected.epg
    out["epg_corrected_ci"] = (corrected.ci_low, corrected.ci_high)
    if profile.quantitative_range:
        low, high = profile.quantitative_range
        out["quantitative_range"] = (low, high)
        out["within_quantitative_range"] = low <= corrected.epg <= high

    limits = profile.limits(conf)
    if limits is not None:
        if profile.published_lod is not None:
            out["published_lod"] = profile.published_lod
        out["lod50"], out["lod50_ci"] = limits["lod50"][0], limits["lod50"][1:]
        out["lod95"], out["lod95_ci"] = limits["lod95"][0], limits["lod95"][1:]
        out["lod95_extrapolated"] = profile.extrapolated(limits["lod95"][0])
        if nominal.readings == 1 and not out["positive"]:
            out["note"] = (f"negative: a content below about {limits['lod95'][0]:.0f} eggs/g "
                           "is missed in more than 5% of single examinations")
    return out
