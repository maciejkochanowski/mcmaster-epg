from mcmaster_epg import validation_data as vd
from mcmaster_epg.factors import VARIANTS


def test_sixteen_combinations_with_eight_levels():
    assert len(vd.COMBINATIONS) == 16
    assert set(vd.PUBLISHED_LOD) == set(vd.PUBLISHED_SENSITIVITY) == set(vd.COMBINATIONS)
    assert {k[2] for k in vd.COMBINATIONS} == set(VARIANTS)
    assert all(len(v) == len(vd.LEVELS) for v in vd.POSITIVE_PERCENT.values())


def test_percentages_are_whole_replicates():
    for key, perc in vd.POSITIVE_PERCENT.items():
        assert all(p * vd.N_REPLICATES % 100 == 0 for p in perc), key


def test_published_rule_reproduces_table_4():
    for key in vd.COMBINATIONS:
        fractions = [p / 100 for p in vd.POSITIVE_PERCENT[key]]
        assert vd.published_lod_rule(fractions) == vd.PUBLISHED_LOD[key], key


def test_rule_returns_none_when_never_reached():
    assert vd.published_lod_rule([0.1] * 8) is None
