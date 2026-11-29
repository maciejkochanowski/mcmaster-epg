"""Egg counts per gram and their counting uncertainty.

The number of eggs seen in the counted volume has mean
``true_epg * recovery / multiplier``. ``recovery`` is the fraction of eggs
that reach the counted volume (1.0 for the nominal method). Counts are
Poisson, or negative binomial with dispersion ``k`` (variance = mean +
mean**2 / k) when samples differ more than counting error explains.
"""

import math

from .epg import poisson_interval


def multiplier(mass_g, suspension_ml, counted_ml):
    """Nominal multiplication factor: eggs counted -> eggs per gram."""
    if mass_g <= 0 or suspension_ml <= 0 or counted_ml <= 0:
        raise ValueError("mass_g, suspension_ml and counted_ml must be positive")
    if counted_ml > suspension_ml:
        raise ValueError("counted_ml cannot exceed suspension_ml")
    return suspension_ml / (mass_g * counted_ml)


def recovery(nominal_multiplier, empirical_multiplier):
    """Fraction of eggs recovered, from nominal and empirical factors."""
    _check_multiplier(nominal_multiplier)
    _check_multiplier(empirical_multiplier)
    return nominal_multiplier / empirical_multiplier


def epg(count, multiplier):
    """Eggs per gram from the number of eggs counted."""
    _check_count(count)
    _check_multiplier(multiplier)
    return count * multiplier


def poisson_ci(count, confidence=0.95):
    """Exact (Garwood) confidence limits for a Poisson mean."""
    _check_count(count)
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between 0 and 1")
    return poisson_interval(count, confidence)


def epg_ci(count, multiplier, confidence=0.95):
    """Exact confidence limits for eggs per gram (counting error only)."""
    _check_multiplier(multiplier)
    lower, upper = poisson_ci(count, confidence)
    return lower * multiplier, upper * multiplier


def detection_probability(true_epg, multiplier, recovery=1.0):
    """Probability that at least one egg is counted (Poisson counts)."""
    return -math.expm1(-_mean_count(true_epg, multiplier, recovery))


def detection_limit(multiplier, probability=0.5, recovery=1.0):
    """Eggs per gram at which eggs are found with the given probability
    (Poisson counts). For the curves fitted to spiked samples see
    ``mcmaster_epg.detection.fitted_limits``."""
    _check_multiplier(multiplier)
    _check_recovery(recovery)
    if not 0 < probability < 1:
        raise ValueError("probability must be between 0 and 1")
    return -math.log1p(-probability) * multiplier / recovery


def expected_cv(true_epg, multiplier, recovery=1.0, replicates=1, k=math.inf):
    """Coefficient of variation of the mean of independent replicate counts:
    sqrt((1 / mean + 1 / k) / replicates)."""
    if replicates < 1:
        raise ValueError("replicates must be at least 1")
    return math.sqrt(_relative_variance(true_epg, multiplier, recovery, k) / replicates)


def replicates_for_cv(true_epg, multiplier, target_cv, recovery=1.0, k=math.inf):
    """Independent replicate counts needed for the mean count to reach target_cv."""
    if target_cv <= 0:
        raise ValueError("target_cv must be positive")
    rel = _relative_variance(true_epg, multiplier, recovery, k)
    return max(1, math.ceil(rel / target_cv**2 - 1e-12))


def _relative_variance(true_epg, multiplier, recovery, k):
    if k <= 0:
        raise ValueError("k must be positive")
    mean = _mean_count(true_epg, multiplier, recovery)
    if mean == 0:
        raise ValueError("true_epg must be positive")
    return 1 / mean + 1 / k


def _mean_count(true_epg, multiplier, recovery):
    if true_epg < 0:
        raise ValueError("true_epg cannot be negative")
    _check_multiplier(multiplier)
    _check_recovery(recovery)
    return true_epg * recovery / multiplier


def _check_count(count):
    if isinstance(count, bool) or not isinstance(count, int) or count < 0:
        raise ValueError("count must be a non-negative integer")


def _check_multiplier(multiplier):
    if multiplier <= 0:
        raise ValueError("multiplier must be positive")


def _check_recovery(recovery):
    # Estimated recoveries can slightly exceed 1 (e.g. 1.03 for Ascaris suum,
    # one grid, pig faeces), so only positivity is required.
    if not recovery > 0:
        raise ValueError("recovery must be positive")
