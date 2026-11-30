"""EPG calculation for the McMaster method with Raynaud's modification."""

from .core import (detection_limit, detection_probability, epg, epg_ci, expected_cv,
                   multiplier, poisson_ci, recovery, replicates_for_cv)
from .counts import fitted_counts
from .data import EMPIRICAL_MULTIPLIER, LIMIT_OF_DETECTION, RAYNAUD_MULTIPLIER
from .detection import (fit_curve, fit_recovery, fitted, fitted_limits, fitted_recovery,
                        lod, pod, pod_curve)
from .epg import (EpgResult, dispersion_test, estimate_epg, negative_binomial_interval,
                  poisson_interval)
from .factors import (EMPIRICAL_WHOLE_CHAMBER_FACTORS, RAYNAUD_FACTORS, VARIANTS,
                      empirical_factor, geometric_factor, raynaud_factor)
from .report import corrected_factor, interpret, interpret_profile
from .profile import (MethodProfile, builtin_profile, load_profile, manual_profile,
                      nominal_profile, save_profile)
from .calibrate import calibrate, read_spiked
from .protocol import (RecordCandidate, RecordCheck, SequentialProtocol, SequentialResult,
                       check_record, expected_recorded_epg, protocol_detection, protocol_lod,
                       reconstruct_record, record_likelihood, recorded_epg_bias,
                       sequential_epg, stage_detection, stage_probabilities)

__version__ = "1.0.1"

__all__ = [
    # simple calculator
    "detection_limit", "detection_probability", "epg", "epg_ci", "expected_cv",
    "multiplier", "poisson_ci", "recovery", "replicates_for_cv",
    "EMPIRICAL_MULTIPLIER", "LIMIT_OF_DETECTION", "RAYNAUD_MULTIPLIER",
    # validated models
    "EMPIRICAL_WHOLE_CHAMBER_FACTORS", "RAYNAUD_FACTORS", "VARIANTS", "EpgResult",
    "corrected_factor", "dispersion_test", "empirical_factor", "estimate_epg", "fit_curve",
    "fit_recovery", "fitted", "fitted_counts", "fitted_limits", "fitted_recovery",
    "geometric_factor", "interpret", "lod", "negative_binomial_interval", "pod",
    "pod_curve", "poisson_interval", "raynaud_factor",
    # method profiles
    "MethodProfile", "builtin_profile", "calibrate", "interpret_profile", "load_profile",
    "manual_profile", "nominal_profile", "read_spiked", "save_profile",
    # sequential protocol
    "RecordCandidate", "RecordCheck", "SequentialProtocol", "SequentialResult",
    "check_record", "expected_recorded_epg", "protocol_detection", "protocol_lod",
    "reconstruct_record", "record_likelihood", "recorded_epg_bias", "sequential_epg",
    "stage_detection", "stage_probabilities",
]
