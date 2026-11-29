import math

import pytest

from mcmaster_epg import (
    EMPIRICAL_MULTIPLIER,
    EMPIRICAL_WHOLE_CHAMBER_FACTORS,
    LIMIT_OF_DETECTION,
    RAYNAUD_FACTORS,
    RAYNAUD_MULTIPLIER,
    detection_limit,
    detection_probability,
    epg,
    epg_ci,
    expected_cv,
    multiplier,
    poisson_ci,
    recovery,
    replicates_for_cv,
)
from mcmaster_epg import validation_data as vd


def test_multiplier_reproduces_raynaud_grid_factors():
    # 2 g in 30 ml, one grid of 0.15 ml and two grids of 0.30 ml
    assert multiplier(2, 30, 0.15) == pytest.approx(100)
    assert multiplier(2, 30, 0.30) == pytest.approx(50)


def test_epg():
    assert epg(7, 15) == 105
    assert epg(0, 100) == 0


# Reference limits: Garwood (1936), as tabulated in standard references.
@pytest.mark.parametrize(
    "count, low, high",
    [(0, 0.0, 3.6889), (1, 0.0253, 5.5716), (5, 1.6235, 11.6683), (10, 4.7954, 18.3904)],
)
def test_poisson_ci_matches_published_limits(count, low, high):
    got_low, got_high = poisson_ci(count)
    assert got_low == pytest.approx(low, abs=5e-4)
    assert got_high == pytest.approx(high, abs=5e-4)


def test_poisson_ci_large_count_close_to_normal_approximation():
    low, high = poisson_ci(2000)
    assert low == pytest.approx(2000 - 1.96 * math.sqrt(2000), rel=0.01)
    assert high == pytest.approx(2000 + 1.96 * math.sqrt(2000), rel=0.01)


def test_poisson_ci_has_stated_coverage_property():
    # by construction P(X >= k | low) = P(X <= k | high) = 0.025
    k = 4
    low, high = poisson_ci(k)
    tail_low = 1 - sum(math.exp(-low) * low**i / math.factorial(i) for i in range(k))
    tail_high = sum(math.exp(-high) * high**i / math.factorial(i) for i in range(k + 1))
    assert tail_low == pytest.approx(0.025, abs=1e-9)
    assert tail_high == pytest.approx(0.025, abs=1e-9)


def test_epg_ci_scales_with_multiplier():
    low, high = poisson_ci(3)
    assert epg_ci(3, 50) == (low * 50, high * 50)


def test_epg_ci_example_in_readme_and_protocol():
    low, high = epg_ci(7, 15)
    assert (round(low, 1), round(high, 1)) == (42.2, 216.3)


def test_detection_probability_and_limit_are_inverse():
    limit = detection_limit(15, probability=0.95, recovery=0.5)
    assert detection_probability(limit, 15, recovery=0.5) == pytest.approx(0.95)
    assert detection_limit(15) == pytest.approx(15 * math.log(2))


def test_recovery_from_published_factors():
    nominal = RAYNAUD_MULTIPLIER["whole_chamber"]
    assert recovery(nominal, EMPIRICAL_MULTIPLIER["Toxocara canis"]) == pytest.approx(15 / 46)


def test_expected_cv_and_replicates():
    # 150 EPG, whole chamber: 10 eggs expected, CV = 1/sqrt(10)
    assert expected_cv(150, 15) == pytest.approx(1 / math.sqrt(10))
    assert expected_cv(150, 15, replicates=4) == pytest.approx(1 / math.sqrt(40))
    assert replicates_for_cv(150, 15, target_cv=0.1) == 10
    assert replicates_for_cv(150, 15, target_cv=1.0) == 1
    n = replicates_for_cv(60, 100, target_cv=0.25, recovery=0.5)
    assert expected_cv(60, 100, recovery=0.5, replicates=n) <= 0.25
    assert expected_cv(60, 100, recovery=0.5, replicates=n - 1) > 0.25


def test_dispersion_raises_cv_and_replicates():
    # negative binomial: relative variance 1/mean + 1/k
    assert expected_cv(150, 15, k=5) == pytest.approx(math.sqrt(1 / 10 + 1 / 5))
    assert replicates_for_cv(150, 15, 0.1, k=5) == 30
    assert replicates_for_cv(150, 15, 0.1, k=math.inf) == 10
    n = replicates_for_cv(80, 15, 0.2, recovery=0.4, k=4.4)
    assert expected_cv(80, 15, recovery=0.4, replicates=n, k=4.4) <= 0.2
    assert expected_cv(80, 15, recovery=0.4, replicates=n - 1, k=4.4) > 0.2


@pytest.mark.parametrize(
    "call",
    [
        lambda: epg(-1, 15),
        lambda: epg(2.5, 15),
        lambda: epg(3, 0),
        lambda: poisson_ci(3, confidence=1.0),
        lambda: detection_limit(15, probability=1.0),
        lambda: detection_limit(15, recovery=0),
        lambda: detection_probability(-5, 15),
        lambda: expected_cv(0, 15),
        lambda: expected_cv(100, 15, k=0),
        lambda: multiplier(2, 30, 40),
    ],
)
def test_invalid_input_is_rejected(call):
    with pytest.raises(ValueError):
        call()


# The simple reference tables (data.py) and the tables used by the fitted
# models (validation_data.py) are transcribed separately; they must agree.
_NAMES = {"toxocara_canis": "Toxocara canis", "trichuris": "Trichuris ovis",
          "ascaris_suum": "Ascaris suum"}


def test_reference_tables_agree():
    assert RAYNAUD_MULTIPLIER == {k: int(v) for k, v in RAYNAUD_FACTORS.items()}
    assert {_NAMES[k]: v for k, v in EMPIRICAL_WHOLE_CHAMBER_FACTORS.items()} == \
        EMPIRICAL_MULTIPLIER
    for (species, matrix, variant), value in vd.PUBLISHED_LOD.items():
        assert LIMIT_OF_DETECTION[variant][f"{_NAMES[species]}, {matrix}"] == value
    assert sum(len(v) for v in LIMIT_OF_DETECTION.values()) == len(vd.PUBLISHED_LOD)
