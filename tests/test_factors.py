import pytest

from mcmaster_epg import factors as f


@pytest.mark.parametrize("variant", ["one_grid", "two_grids", "whole_chamber"])
def test_nominal_factors_follow_from_nominal_volumes(variant):
    assert f.geometric_factor(f.NOMINAL_COUNTED_ML[variant]) == pytest.approx(
        f.RAYNAUD_FACTORS[variant])


def test_full_chamber_volume_gives_factor_10_not_15():
    assert f.geometric_factor(f.CHAMBER_ML) == pytest.approx(10.0)


def test_other_dilution():
    # 4 g in 26 ml read in 0.3 ml (two grids): 30 / (4 * 0.3) = 25
    assert f.geometric_factor(0.3, faeces_g=4, flotation_ml=26) == pytest.approx(25.0)


@pytest.mark.parametrize("bad", [0, -1])
def test_geometric_factor_rejects_non_positive_volume(bad):
    with pytest.raises(ValueError):
        f.geometric_factor(bad)


def test_unknown_variant_and_species():
    with pytest.raises(ValueError):
        f.raynaud_factor("three_grids")
    with pytest.raises(ValueError):
        f.empirical_factor("ancylostoma")


@pytest.mark.parametrize("key,expected", [
    (("toxocara_canis", "dog"), 46), (("trichuris", "dog"), 28),
    (("ascaris_suum", "dog"), 21), (("ascaris_suum", "pig"), 21)])
def test_empirical_factors_are_inverse_published_slopes(key, expected):
    assert round(1 / f.PUBLISHED_REGRESSIONS[key]["slope"]) == expected
    assert f.EMPIRICAL_WHOLE_CHAMBER_FACTORS[key[0]] == expected
