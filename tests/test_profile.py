import math

import numpy as np
import pytest

from mcmaster_epg import validation_data as vd
from mcmaster_epg.core import detection_limit
from mcmaster_epg.count_model_ci import COUNT_MODEL_BOOTSTRAP
from mcmaster_epg.counts import fitted_counts
from mcmaster_epg.detection import fitted_limits
from mcmaster_epg.herd import fraction_above, herd_mean
from mcmaster_epg.profile import (PERCENTILES, builtin_profile, from_dict, load_profile,
                                  manual_profile, model_lod, nominal_profile, save_profile,
                                  to_dict)
from mcmaster_epg.report import interpret, interpret_profile


@pytest.mark.parametrize("key", vd.COMBINATIONS)
def test_builtin_profile_carries_the_validation(key):
    species, matrix, variant = key
    p = builtin_profile(variant, species, matrix)
    fit = fitted_counts(*key)
    assert (p.recovery, p.k) == (fit.recovery, fit.k)
    assert p.limits() == fitted_limits(*key)
    assert p.published_lod == vd.PUBLISHED_LOD[key]
    r_q, k_q = COUNT_MODEL_BOOTSTRAP[key]
    assert p.ranges(0.95) == ((r_q[2], r_q[3]), (k_q[2], k_q[3]))


def test_builtin_whole_chamber_uses_published_factor():
    assert builtin_profile("whole_chamber", "toxocara_canis").effective_factor == 46
    grid = builtin_profile("one_grid", "toxocara_canis")
    assert grid.effective_factor == pytest.approx(100 / grid.recovery)


def test_unvalidated_combinations():
    with pytest.raises(ValueError):
        builtin_profile("one_grid", "toxocara_canis", "pig")
    loose = builtin_profile("whole_chamber", "toxocara_canis", "pig", strict=False)
    assert loose.effective_factor == 46 and loose.limits() is None
    assert not builtin_profile("one_grid", "toxocara_canis", "pig", strict=False).has_correction


def test_nominal_profile():
    p = nominal_profile(50)
    assert not p.has_correction and p.limits() is None and not p.has_ranges
    assert interpret_profile([3], p)["epg_nominal"] == 150


def test_model_lod():
    assert model_lod(0.5, 15) == pytest.approx(detection_limit(15))
    assert model_lod(0.95, 15, 0.4) == pytest.approx(detection_limit(15, 0.95, 0.4))
    p = manual_profile(15, 0.4, 3.0)
    x = model_lod(0.9, 15, 0.4, 3.0)
    assert p.tail(1, x) == pytest.approx(0.9)


def test_manual_percentiles_reproduce_the_interval():
    p = manual_profile(50, 0.6, 3.0, (0.5, 0.75), (1.5, 8.0))
    (r_lo, r_hi), (k_lo, k_hi) = p.ranges(0.95)
    assert (r_lo, r_hi) == pytest.approx((0.5, 0.75))
    assert (k_lo, k_hi) == pytest.approx((1.5, 8.0))
    (r_lo2, r_hi2), _ = p.ranges(0.9875)
    assert r_lo2 < r_lo and r_hi2 > r_hi
    est, lo, hi = p.lod(0.5)
    assert lo < est < hi


def test_manual_poisson_with_lower_limit_of_k():
    p = manual_profile(50, 0.6, math.inf, (0.5, 0.7), (10.0, math.inf))
    assert p.ranges(0.95)[1] == (10.0, math.inf)


def test_manual_checks():
    with pytest.raises(ValueError):
        manual_profile(50, 0.6, recovery_ci=(0.7, 0.8))
    with pytest.raises(ValueError):
        manual_profile(-1)


def test_json_round_trip(tmp_path):
    for p in (builtin_profile("whole_chamber", "ascaris_suum", "pig"),
              builtin_profile("one_grid", "toxocara_canis"),
              manual_profile(50, 0.6, math.inf, (0.5, 0.7), (10.0, math.inf)),
              nominal_profile(7)):
        f = tmp_path / "p.json"
        save_profile(p, f)
        assert load_profile(f) == p
    with pytest.raises(ValueError):
        from_dict({"factor": 1})
    d = to_dict(nominal_profile(7))
    d["format_version"] = 99
    with pytest.raises(ValueError):
        from_dict(d)


def test_interpret_wrapper_is_the_builtin_profile():
    for counts in (0, 5, [1, 4]):
        assert interpret(counts, "whole_chamber", "trichuris") == \
            interpret_profile(counts, builtin_profile("whole_chamber", "trichuris"))


def test_manual_profile_in_sample_and_herd_results():
    p = manual_profile(50, 0.5, 4.0, (0.4, 0.6), (2.0, 9.0), name="sheep strongyles")
    rec = interpret_profile([3], p)
    assert rec["epg_corrected"] == pytest.approx(300) and rec["dispersion_k"] == 4.0
    assert rec["correction_source"] == "entered recovery" and "published_lod" not in rec
    y = [0] * 15 + [1, 2, 2, 4, 7, 11]
    f = fraction_above(y, 200, p)
    assert 0 <= f["lower"] <= f["upper"] <= 1
    m = herd_mean(y, p)
    assert m["mean_epg"] == pytest.approx(np.mean(y) * 100)


def test_percentile_levels():
    assert PERCENTILES == tuple(sorted(PERCENTILES))
    with pytest.raises(ValueError):
        builtin_profile("whole_chamber", "trichuris").ranges(0.90)
