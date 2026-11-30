import math
from dataclasses import replace
from fractions import Fraction

import numpy as np
import pytest
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import binom, nbinom, poisson

from mcmaster_epg import (SequentialProtocol, check_record, expected_recorded_epg,
                          negative_binomial_interval, protocol_detection, protocol_lod,
                          reconstruct_record, record_likelihood, recorded_epg_bias,
                          sequential_epg, stage_detection, stage_probabilities)
from mcmaster_epg.profile import builtin_profile, manual_profile, model_lod, nominal_profile
from mcmaster_epg.protocol import AMBIGUITY_WEIGHT, DEFAULT_ALPHA, _limits

NOMINAL = SequentialProtocol()
# negative binomial everywhere, no ranges: p = (15/50) * 0.8 / 0.6 = 0.4
NB = SequentialProtocol((manual_profile(50, 0.8, 3.0), manual_profile(15, 0.6, 4.0),
                         manual_profile(7, 0.3, 2.0)))
TOXOCARA = SequentialProtocol(species="toxocara_canis", matrix="dog")
PIG = SequentialProtocol(species="ascaris_suum", matrix="pig")
PROTOCOLS = [NOMINAL, NB, TOXOCARA, PIG]
CMAX = 400


# ------------------------------------------------------------------ oracle
def _params(protocol):
    chamber, slide = protocol.profiles[1], protocol.profiles[2]
    return chamber.recovery, chamber.k, slide.recovery, slide.k, protocol.p


def _pmf(x, mean, k):
    if math.isinf(k):
        return poisson.pmf(x, mean)
    return nbinom.pmf(x, k, k / (k + mean))


def _oracle(protocol, lam, cmax=CMAX):
    """Probabilities of all records by enumeration of (C, G, S)."""
    r_c, k_c, r_s, k_s, p = _params(protocol)
    f2, f3 = protocol.factors[1], protocol.factors[2]
    n = np.arange(cmax + 1)
    p_c = _pmf(n, r_c * lam / f2, k_c)
    p_s = _pmf(n, r_s * lam / f3, k_s)
    grid = binom.pmf(n[:, None], n[None, :], p) @ p_c      # P(G = g)
    stage1 = grid.copy()
    stage1[0] = 0.0
    stage2 = p_c * (1 - p) ** n
    stage2[0] = 0.0
    stage3 = p_c[0] * p_s
    stage3[0] = 0.0
    return {"stage1": stage1, "stage2": stage2, "stage3": stage3,
            "negative": p_c[0] * p_s[0]}


# ------------------------------------------------------------------ construction
def test_default_protocol_is_nominal():
    assert NOMINAL.factors == (50.0, 15.0, 7.0)
    assert NOMINAL.labels == ("two_grids", "whole_chamber", "flotation_slide")
    assert NOMINAL.p == pytest.approx(0.3)
    assert NOMINAL.p_source == "profiles" and NOMINAL.p_given is None
    assert not NOMINAL.has_ranges


def test_p_derivation_and_values():
    for protocol in (NB, PIG, TOXOCARA):
        grid, chamber = protocol.profiles[0], protocol.profiles[1]
        assert protocol.p == pytest.approx(0.3 * grid.recovery / chamber.recovery)
    assert PIG.p == pytest.approx(0.41, abs=0.005)
    assert TOXOCARA.p == pytest.approx(0.32, abs=0.005)
    assert SequentialProtocol(species="trichuris").p == pytest.approx(0.35, abs=0.005)
    assert SequentialProtocol(species="ascaris_suum", matrix="dog").p == pytest.approx(
        0.41, abs=0.005)
    assert NB.p == pytest.approx(0.4)


def test_explicit_p_is_used_as_is():
    protocol = SequentialProtocol(p=0.45)
    assert protocol.p == 0.45 and protocol.p_source == "given" and protocol.p_given == 0.45
    assert protocol.p_range(0.95) == (0.45, 0.45)
    assert SequentialProtocol(PIG.profiles, p=np.float64(0.3)).p == 0.3


@pytest.mark.parametrize("p", [0, 1, -0.2, 1.5, math.nan, math.inf, True, "0.3", [0.3]])
def test_p_validation(p):
    with pytest.raises(ValueError):
        SequentialProtocol(p=p)


def test_derived_p_outside_unit_interval_asks_for_explicit_p():
    stages = (manual_profile(50, 5.0), manual_profile(15, 0.6), manual_profile(7, 1.0))
    with pytest.raises(ValueError, match="explicitly"):
        SequentialProtocol(stages)
    assert SequentialProtocol(stages, p=0.5).p == 0.5


def test_stage_validation():
    with pytest.raises(ValueError):
        SequentialProtocol(("two_grids", "whole_chamber"))
    with pytest.raises(ValueError):
        SequentialProtocol(("two_grids", "whole_chamber", "flotation_slide", "one_grid"))
    with pytest.raises(TypeError):
        SequentialProtocol("abc")
    with pytest.raises(TypeError):
        SequentialProtocol(("two_grids", 15, "flotation_slide"))
    with pytest.raises(TypeError):
        SequentialProtocol(5)
    with pytest.raises(ValueError):
        SequentialProtocol(("two_grids", "nonsense", "flotation_slide"))
    with pytest.raises(ValueError):          # not a validated combination
        SequentialProtocol(species="toxocara_canis", matrix="pig")
    with pytest.raises(ValueError):          # labels must be distinct
        SequentialProtocol(("one_grid", "one_grid", "flotation_slide"))
    with pytest.raises(TypeError):
        sequential_epg(1, 2, "not a protocol")


def test_profile_items_and_labels():
    grid = nominal_profile(50, variant="my_grid")
    protocol = SequentialProtocol((grid, manual_profile(15, 0.6), "flotation_slide"),
                                  species="ascaris_suum", matrix="pig")
    assert protocol.labels == ("my_grid", "stage_2", "flotation_slide")
    assert protocol.profiles[0] is grid
    # the species of the variant name applies to string items only
    assert protocol.profiles[2].species == "ascaris_suum"
    assert protocol.profiles[1].species is None


def test_equality_hash_repr():
    assert SequentialProtocol(species="ascaris_suum", matrix="pig") == PIG
    assert hash(SequentialProtocol(species="ascaris_suum", matrix="pig")) == hash(PIG)
    assert NOMINAL != SequentialProtocol(p=0.3)
    assert NOMINAL != PIG
    assert NOMINAL != "x"
    assert len({NOMINAL, SequentialProtocol(), PIG}) == 2
    assert "two_grids" in repr(NOMINAL) and "p=0.3" in repr(SequentialProtocol(p=0.3))
    assert "(profiles)" in NOMINAL.describe() and "(given)" in SequentialProtocol(
        p=0.3).describe()


def test_stage_number_and_label():
    assert [NOMINAL.stage_number(s) for s in (1, 2, 3, 0, "negative")] == [1, 2, 3, 0, 0]
    assert NOMINAL.stage_number(np.int64(2)) == 2
    assert NOMINAL.stage_number("whole_chamber") == 2
    assert NOMINAL.stage_number(None, allow_unknown=True) is None
    for bad in (None, True, 4, -1, 1.0, "grid", [1]):
        with pytest.raises(ValueError):
            NOMINAL.stage_number(bad)
    assert NOMINAL.stage_label(0) == "negative"
    assert NOMINAL.stage_label(3) == "flotation_slide"


def test_p_range_with_profile_ranges():
    p_lo, p_hi = PIG.p_range(0.975)
    (g_lo, g_hi), _ = PIG.profiles[0].ranges(0.975)
    (c_lo, c_hi), _ = PIG.profiles[1].ranges(0.975)
    assert p_lo == pytest.approx(0.3 * g_lo / c_hi) and p_hi == pytest.approx(0.3 * g_hi / c_lo)
    assert p_lo < PIG.p < p_hi < 1
    with pytest.raises(ValueError, match="supported"):
        PIG.p_range(0.99)
    assert NB.p_range(0.95) == (NB.p, NB.p)


# ------------------------------------------------------------------ probabilities
@pytest.mark.parametrize("protocol", PROTOCOLS)
@pytest.mark.parametrize("lam", [0.0, 3.0, 40.0, 200.0])
def test_records_sum_to_one_and_match_enumeration(protocol, lam):
    probs = _oracle(protocol, lam)
    total = sum(v.sum() if hasattr(v, "sum") else v for v in probs.values())
    assert total == pytest.approx(1.0, abs=1e-9)
    sp = stage_probabilities(lam, protocol)
    assert sum(sp.values()) == pytest.approx(1.0, abs=1e-12)
    assert sp["stage_1"] == pytest.approx(probs["stage1"].sum(), abs=1e-9)
    assert sp["stage_2"] == pytest.approx(probs["stage2"].sum(), abs=1e-9)
    assert sp["stage_3"] == pytest.approx(probs["stage3"].sum(), abs=1e-9)
    assert sp["negative"] == pytest.approx(probs["negative"], abs=1e-9)
    for g in (1, 2, 7):
        assert record_likelihood(1, g, lam, protocol) == pytest.approx(
            probs["stage1"][g], abs=1e-12)
    for c in (1, 3, 9):
        assert record_likelihood(2, c, lam, protocol) == pytest.approx(
            probs["stage2"][c], abs=1e-12)
    for s in (1, 4):
        assert record_likelihood(3, s, lam, protocol) == pytest.approx(
            probs["stage3"][s], abs=1e-12)
    assert record_likelihood(0, 0, lam, protocol) == pytest.approx(probs["negative"], abs=1e-12)


@pytest.mark.parametrize("protocol", [NOMINAL, NB])
def test_grid_marginal_is_thinned_chamber_count(protocol):
    r_c, k_c, _, _, p = _params(protocol)
    lam = 60.0
    m_c = r_c * lam / protocol.factors[1]
    n = np.arange(0, 300)
    p_c = _pmf(n, m_c, k_c)
    for g in range(1, 9):
        thinned = float(np.sum(p_c * binom.pmf(g, n, p)))
        assert record_likelihood(1, g, lam, protocol) == pytest.approx(thinned, rel=1e-9)
        assert record_likelihood(1, g, lam, protocol) == pytest.approx(
            _pmf(g, p * m_c, k_c), rel=1e-9)


def test_probability_helpers_vectorised_and_exact_at_zero():
    epg = np.array([0.0, 5.0, 50.0, 500.0])
    sp = stage_probabilities(epg, PIG)
    assert all(isinstance(v, np.ndarray) and v.shape == (4,) for v in sp.values())
    assert [sp[k][0] for k in ("stage_1", "stage_2", "stage_3", "negative")] == [0, 0, 0, 1]
    assert isinstance(stage_probabilities(5.0, PIG)["stage_1"], float)
    for i, e in enumerate(epg):
        assert stage_probabilities(float(e), PIG)["stage_2"] == pytest.approx(sp["stage_2"][i])
    det = protocol_detection(epg, PIG)
    assert det[0] == 0 and np.all(np.diff(det) > 0)
    assert isinstance(protocol_detection(5, PIG), float)
    lik = record_likelihood(1, 2, epg, PIG)
    assert lik.shape == (4,) and lik[0] == 0
    assert record_likelihood(0, 0, 0.0, PIG) == 1.0


@pytest.mark.parametrize("bad", [-1.0, math.nan, math.inf, True, "a", [[1.0, 2.0]]])
def test_epg_validation(bad):
    for fn in (lambda e: stage_probabilities(e, PIG), lambda e: protocol_detection(e, PIG),
               lambda e: stage_detection(e, PIG), lambda e: expected_recorded_epg(e, PIG),
               lambda e: record_likelihood(1, 1, e, PIG)):
        with pytest.raises(ValueError):
            fn(bad)
    with pytest.raises(ValueError):
        recorded_epg_bias(0.0, PIG)


def test_reference_detection_probabilities():
    expected = {10: 0.527, 25: 0.843, 50: 0.974, 100: 0.999}
    for epg, value in expected.items():
        assert protocol_detection(epg, PIG) == pytest.approx(value, abs=0.002)
    assert stage_detection(10, PIG)["two_grids"] == pytest.approx(0.180, abs=0.002)
    assert stage_detection(25, PIG)["whole_chamber"] == pytest.approx(0.708, abs=0.002)
    assert stage_detection(50, PIG)["flotation_slide"] == pytest.approx(0.696, abs=0.002)


def test_stage_detection_equals_profile_tail():
    for protocol in (PIG, NB, NOMINAL):
        for epg in (3.0, 40.0):
            sd = stage_detection(epg, protocol)
            for label, prof in zip(protocol.labels, protocol.profiles):
                assert sd[label] == pytest.approx(prof.tail(1, epg))
    # the protocol detects more than the chamber or the slide alone
    sd = stage_detection(10, PIG)
    assert protocol_detection(10, PIG) > max(sd["whole_chamber"], sd["flotation_slide"])


# ------------------------------------------------------------------ expected recorded value
@pytest.mark.parametrize("protocol", PROTOCOLS)
@pytest.mark.parametrize("lam", [4.0, 50.0, 300.0])
def test_expected_recorded_epg_matches_enumeration(protocol, lam):
    probs = _oracle(protocol, lam)
    n = np.arange(CMAX + 1)
    f1, f2, f3 = protocol.factors
    expected = (f1 * np.sum(n * probs["stage1"]) + f2 * np.sum(n * probs["stage2"])
                + f3 * np.sum(n * probs["stage3"]))
    assert expected_recorded_epg(lam, protocol) == pytest.approx(expected, rel=1e-9)
    assert recorded_epg_bias(lam, protocol) == pytest.approx(expected / lam - 1, rel=1e-8)


def test_reference_bias_of_recorded_epg():
    nominal = {25: 0.61, 50: 0.29, 100: 0.10, 200: 0.01, 500: 0.0}
    profiles = {25: 0.32, 50: 0.19, 100: 0.07, 200: 0.02, 500: 0.01}
    for epg in nominal:
        assert recorded_epg_bias(epg, NOMINAL) == pytest.approx(nominal[epg], abs=0.02)
        assert recorded_epg_bias(epg, PIG) == pytest.approx(profiles[epg], abs=0.02)
    bias = recorded_epg_bias(np.array([25.0, 50.0, 100.0, 200.0]), NOMINAL)
    assert np.all(np.diff(bias) < 0)


# ------------------------------------------------------------------ estimates
def test_point_estimates():
    assert sequential_epg(1, 5, NOMINAL).epg == pytest.approx(250.0)
    assert sequential_epg(2, 10, NOMINAL).epg == pytest.approx(150.0)
    # (3, s) Poisson: lam = s / (1/15 + 1/7)
    assert sequential_epg(3, 4, NOMINAL).epg == pytest.approx(4 / (1 / 15 + 1 / 7), rel=1e-9)
    assert sequential_epg(1, 5, NB).epg == pytest.approx(5 * 15 / (0.4 * 0.6))
    assert sequential_epg(1, 5, PIG).epg == pytest.approx(5 * 50 / PIG.profiles[0].recovery)
    assert sequential_epg(2, 10, PIG).epg == pytest.approx(150 / PIG.profiles[1].recovery)


@pytest.mark.parametrize("protocol,s", [(NB, 3), (NB, 12), (PIG, 2), (TOXOCARA, 5)])
def test_stage3_estimate_maximises_the_likelihood(protocol, s):
    est = sequential_epg(3, s, protocol).epg
    r_c, k_c, r_s, k_s, _ = _params(protocol)
    f2, f3 = protocol.factors[1], protocol.factors[2]

    def neg_loglik(x):
        lam = math.exp(x)
        ll = float(np.log(_pmf(0, r_c * lam / f2, k_c)) + np.log(_pmf(s, r_s * lam / f3, k_s)))
        return -ll

    best = minimize_scalar(neg_loglik, bounds=(math.log(est) - 3, math.log(est) + 3),
                           method="bounded", options={"xatol": 1e-10})
    assert math.log(est) == pytest.approx(best.x, abs=1e-4)


def test_negative_record():
    for args in ((0, 0), ("negative", 0), (3, 0)):
        r = sequential_epg(*args, NOMINAL)
        assert (r.stage, r.label, r.count, r.recorded_epg, r.epg, r.ci_low) == (
            0, "negative", 0, 0.0, 0.0, 0.0)
    t = 0.025
    a, b = 1 / 15, 1 / 7
    assert sequential_epg(0, 0, NOMINAL).ci_high == pytest.approx(-math.log(t) / (a + b),
                                                                  rel=1e-9)
    # NB case: P(C=0) P(S=0) = t
    hi = sequential_epg(0, 0, NB).ci_high
    r_c, k_c, r_s, k_s, _ = _params(NB)
    prob = _pmf(0, r_c * hi / 15, k_c) * _pmf(0, r_s * hi / 7, k_s)
    assert prob == pytest.approx(t, rel=1e-8)


def test_result_fields():
    r = sequential_epg("whole_chamber", np.int64(10), PIG, conf=0.95)
    assert (r.stage, r.label, r.count, r.recorded_epg) == (2, "whole_chamber", 10, 150.0)
    assert r.conf == 0.95 and r.p == PIG.p and r.parameter_uncertainty
    assert r.method == "exact, estimate order"
    assert not sequential_epg(1, 3, NOMINAL).parameter_uncertainty
    assert sequential_epg(1, 3.0, NOMINAL).count == 3
    assert sequential_epg(3, 4, NOMINAL).recorded_epg == 28.0


@pytest.mark.parametrize("protocol", PROTOCOLS)
@pytest.mark.parametrize("conf", [0.90, 0.95])
def test_estimate_inside_interval(protocol, conf):
    counts = (1, 5, 20) if protocol.has_ranges else (1, 2, 5, 20, 80)
    for stage in (1, 2, 3):
        for count in counts:
            r = sequential_epg(stage, count, protocol, conf)
            assert 0 <= r.ci_low <= r.epg <= r.ci_high
            wider = sequential_epg(stage, count, protocol, 0.975 if protocol.has_ranges else 0.99)
            assert wider.ci_high >= r.ci_high and wider.ci_low <= r.ci_low
    r = sequential_epg(0, 0, protocol, conf)
    assert r.ci_low == r.epg == 0 and r.ci_high > 0


# ------------------------------------------------------------------ interval oracle
def _strip(protocol, p=None):
    """The protocol with the parameter ranges of its profiles removed."""
    return SequentialProtocol(tuple(replace(q, percentiles=(), recovery_q=(), k_q=())
                                    for q in protocol.profiles), p=p)


PIG_FIXED = _strip(PIG)
TOXOCARA_FIXED = _strip(TOXOCARA)
FIXED = [NOMINAL, NB, PIG_FIXED]
TIE = 1e-9


def _stage3_estimate(s, theta, factors):
    """Maximiser of log P(C=0) + log P(S=s): root of the score in closed form."""
    r_c, k_c, r_s, k_s, _ = theta
    a, b = r_c / factors[1], r_s / factors[2]

    def score(x):
        lam = math.exp(x)
        chamber = -a if math.isinf(k_c) else -a * k_c / (k_c + a * lam)
        slide = s / lam - (b if math.isinf(k_s) else (s + k_s) * b / (k_s + b * lam))
        return chamber + slide
    return math.exp(brentq(score, -25, 25, xtol=1e-14))


def _estimate(stage, count, theta, factors):
    r_c, _, _, _, p = theta
    if stage == 1:
        return factors[1] * count / (p * r_c)
    if stage == 2:
        return factors[1] * count / r_c
    return _stage3_estimate(count, theta, factors)


def _is_below(e, x):
    return e <= x or abs(e - x) <= TIE * max(e, x)


def _records_below(x, theta, factors):
    """{stage: (counts, estimates)} of the records with estimate <= x (ties
    included); the negative record (estimate 0) is always below."""
    r_c, _, _, _, p = theta
    out = {}
    for stage, unit in ((1, factors[1] / (p * r_c)), (2, factors[1] / r_c)):
        n = 1
        while _is_below(n * unit, x):
            n += 1
        counts = np.arange(1, n)
        out[stage] = (counts, counts * unit)
    estimates = []
    while True:
        e = _stage3_estimate(len(estimates) + 1, theta, factors)
        if not _is_below(e, x):
            break
        estimates.append(e)
    out[3] = (np.arange(1, len(estimates) + 1), np.array(estimates))
    return out


def _oracle_tails(lam, x, below, theta, factors):
    """(P(T >= x), P(T <= x)) at the array lam by enumeration of the records
    below x: P(T >= x) = 1 - P(T <= x) + P(T = x)."""
    r_c, k_c, r_s, k_s, p = theta
    lam = np.asarray(lam, dtype=float)[:, None]
    m_c, m_s = r_c * lam / factors[1], r_s * lam / factors[2]
    c0 = _pmf(0, m_c, k_c)
    n1, n2, n3 = below[1][0], below[2][0], below[3][0]
    probs = np.hstack([c0 * _pmf(0, m_s, k_s), _pmf(n1[None, :], p * m_c, k_c),
                       _pmf(n2[None, :], m_c, k_c) * (1 - p) ** n2[None, :],
                       c0 * _pmf(n3[None, :], m_s, k_s)])
    est = np.concatenate([[0.0], below[1][1], below[2][1], below[3][1]])
    tie = np.abs(est - x) <= TIE * np.maximum(est, x)
    lower = probs.sum(axis=1)
    return 1.0 - lower + probs[:, tie].sum(axis=1), lower


def _oracle_interval(stage, count, theta, factors, tail):
    """Hull of {lam : P(T >= x) > tail and P(T <= x) > tail}: a 1% grid on
    log lam, ends refined by repeated subdivision."""
    r_c, k_c, r_s, k_s, _ = theta
    if stage == 0:
        def negative(v):
            lam = math.exp(v)
            return _pmf(0, r_c * lam / factors[1], k_c) * _pmf(0, r_s * lam / factors[2],
                                                                k_s) - tail
        return 0.0, math.exp(brentq(negative, -25, 25, xtol=1e-14))
    x = _estimate(stage, count, theta, factors)
    below = _records_below(x, theta, factors)

    def accepted(u):
        upper, lower = _oracle_tails(np.exp(np.atleast_1d(u)), x, below, theta, factors)
        return (upper > tail) & (lower > tail)

    u = np.arange(math.log(x) - 8, math.log(x) + 8, 0.01)
    inside = np.flatnonzero(accepted(u))
    i0, i1 = inside[0], inside[-1]
    assert 0 < i0 and i1 < len(u) - 1

    def refine(out, inn):
        # repeated subdivision of the cell [out, inn] (out rejected, inn accepted)
        for _ in range(6):
            pts = np.linspace(out, inn, 33)
            first = int(np.argmax(accepted(pts)))         # pts[-1] is accepted
            out, inn = pts[first - 1], pts[first]
        return math.exp(0.5 * (out + inn))
    return refine(u[i0 - 1], u[i0]), refine(u[i1 + 1], u[i1])


def _oracle_corners(protocol, level):
    """Consistent corners (rC, kC, rS, kS, p): p from each corner's own rG and
    rC when derived, fixed when given."""
    (rg_lo, rg_hi), _ = protocol.profiles[0].ranges(level)
    (rc_lo, rc_hi), (kc_lo, kc_hi) = protocol.profiles[1].ranges(level)
    (rs_lo, rs_hi), (ks_lo, ks_hi) = protocol.profiles[2].ranges(level)
    f1, f2 = protocol.factors[0], protocol.factors[1]
    corners = set()
    for r_g in (rg_lo, rg_hi):
        for r_c in (rc_lo, rc_hi):
            for k_c in (kc_lo, kc_hi):
                for r_s in (rs_lo, rs_hi):
                    for k_s in (ks_lo, ks_hi):
                        p = protocol.p_given
                        if p is None:
                            p = min(f2 / f1 * r_g / r_c, 1 - 1e-9)
                        corners.add((r_c, k_c, r_s, k_s, p))
    return corners


def _oracle_envelope(protocol, stage, count, conf):
    alpha = 1 - conf
    limits = [_oracle_interval(stage, count, theta, protocol.factors, alpha / 4)
              for theta in _oracle_corners(protocol, 1 - alpha / 2)]
    return min(lo for lo, _ in limits), max(hi for _, hi in limits)


# ------------------------------------------------------------------ interval: known parameters
@pytest.mark.parametrize("protocol", FIXED + [TOXOCARA_FIXED, SequentialProtocol(p=0.45)])
@pytest.mark.parametrize("record", [(1, 1), (1, 3), (1, 12), (2, 1), (2, 5), (2, 12),
                                    (3, 1), (3, 4), (0, 0)])
def test_interval_matches_enumeration_oracle(protocol, record):
    conf = 0.95
    r = sequential_epg(*record, protocol, conf)
    lo, hi = _oracle_interval(*record, _params(protocol), protocol.factors, (1 - conf) / 2)
    assert r.ci_low == pytest.approx(lo, rel=1e-6, abs=1e-12)
    assert r.ci_high == pytest.approx(hi, rel=1e-6)
    assert not r.parameter_uncertainty


@pytest.mark.parametrize("conf", [0.90, 0.975])
@pytest.mark.parametrize("record", [(1, 2), (2, 4), (3, 2)])
def test_interval_matches_oracle_at_other_levels(conf, record):
    for protocol in (NB, PIG_FIXED):
        r = sequential_epg(*record, protocol, conf)
        lo, hi = _oracle_interval(*record, _params(protocol), protocol.factors, (1 - conf) / 2)
        assert (r.ci_low, r.ci_high) == pytest.approx((lo, hi), rel=1e-6)


# A. suum / pig, conf 0.95: values of the enumeration oracle of this file
# (point parameters, and the envelope over the consistent corners)
PINNED_FIXED = {(2, 5): (30.1362, 356.634), (2, 12): (80.5535, 508.093),
                (1, 3): (30.6963, 434.601)}
PINNED_RANGES = {(2, 5): (9.43710, 396.197), (2, 12): (48.6034, 746.286),
                 (1, 3): (19.9228, 637.616)}


def test_pinned_oracle_values():
    for record, (lo, hi) in PINNED_FIXED.items():
        assert _oracle_interval(*record, _params(PIG_FIXED), PIG_FIXED.factors,
                                0.025) == pytest.approx((lo, hi), rel=1e-5)
        r = sequential_epg(*record, PIG_FIXED)
        assert (r.ci_low, r.ci_high) == pytest.approx((lo, hi), rel=1e-5)
    for record, (lo, hi) in PINNED_RANGES.items():
        r = sequential_epg(*record, PIG)
        assert (r.ci_low, r.ci_high) == pytest.approx((lo, hi), rel=1e-5)
    # the stage-2 lower limits increase with the count and are informative
    assert PINNED_FIXED[(2, 12)][0] > PINNED_FIXED[(2, 5)][0] > 0.25 * sequential_epg(
        2, 5, PIG_FIXED).epg


@pytest.mark.parametrize("protocol", [NOMINAL, NB])
@pytest.mark.parametrize("record", [(1, 2), (2, 3), (3, 2)])
def test_estimate_ordered_tails_are_monotone_in_the_true_epg(protocol, record):
    # not needed for validity (the hull is taken), but where it holds the hull
    # is the root solution of the two tail equations
    theta, factors = _params(protocol), protocol.factors
    x = _estimate(*record, theta, factors)
    below = _records_below(x, theta, factors)
    lam = np.exp(np.linspace(math.log(x) - 6, math.log(x) + 4, 400))
    upper, lower = _oracle_tails(lam, x, below, theta, factors)
    assert np.all(np.diff(upper) >= -1e-12)
    assert np.all(np.diff(lower) <= 1e-12)


@pytest.mark.parametrize("protocol", [NOMINAL, NB])
@pytest.mark.parametrize("conf", [0.90, 0.95, 0.99])
@pytest.mark.parametrize("g", [1, 2, 3, 5, 12, 40])
def test_stage1_interval_close_to_negative_binomial_interval(protocol, conf, g):
    k = protocol.profiles[1].k
    scale = protocol.factors[0] / protocol.profiles[0].recovery          # f1 / rG
    lo, hi = negative_binomial_interval(g, k, conf)
    r = sequential_epg(1, g, protocol, conf)
    assert r.ci_low <= lo * scale * (1 + 1e-9)
    assert r.ci_high <= hi * scale * (1 + 1e-9)
    assert r.ci_low >= 0.99 * lo * scale
    assert r.ci_high >= (0.99 if g >= 3 else 0.9) * hi * scale


@pytest.mark.parametrize("protocol", FIXED + [TOXOCARA_FIXED])
def test_limits_monotone_in_the_count(protocol):
    for stage in (1, 2, 3):
        rs = [sequential_epg(stage, n, protocol) for n in range(1, 31)]
        lows = np.array([r.ci_low for r in rs])
        highs = np.array([r.ci_high for r in rs])
        assert np.all(lows[1:] >= lows[:-1] * (1 - 1e-9))
        assert np.all(highs[1:] >= highs[:-1] * (1 - 1e-9))
    lows = np.array([sequential_epg(2, c, protocol).ci_low for c in range(1, 21)])
    assert np.all(np.diff(lows) > 0)
    r = sequential_epg(2, 9, protocol)
    assert r.ci_low / r.epg >= 0.1


def test_ties_between_stages_are_one_outcome():
    for a, b in (((1, 3), (2, 10)), ((1, 6), (2, 20))):
        ra, rb = sequential_epg(*a, NOMINAL), sequential_epg(*b, NOMINAL)
        assert ra.epg == pytest.approx(rb.epg, rel=1e-12)
        assert (ra.ci_low, ra.ci_high) == pytest.approx((rb.ci_low, rb.ci_high), rel=1e-9)
    half = SequentialProtocol(p=0.5)
    ra, rb = sequential_epg(1, 1, half), sequential_epg(2, 2, half)
    assert ra.epg == pytest.approx(rb.epg, rel=1e-12)
    assert (ra.ci_low, ra.ci_high) == pytest.approx((rb.ci_low, rb.ci_high), rel=1e-9)


def test_negative_interval_with_ranges():
    conf = 0.95
    alpha = 1 - conf
    for protocol in (PIG, TOXOCARA):
        (rc_lo, rc_hi), (kc_lo, kc_hi) = protocol.profiles[1].ranges(1 - alpha / 2)
        (rs_lo, rs_hi), (ks_lo, ks_hi) = protocol.profiles[2].ranges(1 - alpha / 2)
        highs = [_oracle_interval(0, 0, (r_c, k_c, r_s, k_s, 0.5), protocol.factors,
                                  alpha / 4)[1]
                 for r_c in (rc_lo, rc_hi) for k_c in (kc_lo, kc_hi)
                 for r_s in (rs_lo, rs_hi) for k_s in (ks_lo, ks_hi)]
        r = sequential_epg(0, 0, protocol, conf)
        assert r.ci_low == 0 and r.ci_high == pytest.approx(max(highs), rel=1e-8)


# ------------------------------------------------------------------ interval: parameter ranges
@pytest.mark.parametrize("conf", [0.90, 0.95, 0.975])
@pytest.mark.parametrize("record", [(1, 4), (2, 5)])
def test_interval_with_ranges_matches_envelope_oracle(conf, record):
    low, high = _oracle_envelope(TOXOCARA, *record, conf)
    result = sequential_epg(*record, TOXOCARA, conf)
    assert result.conf == conf and result.parameter_uncertainty
    assert result.ci_low == pytest.approx(low, rel=1e-6)
    assert result.ci_high == pytest.approx(high, rel=1e-6)
    assert result.ci_low <= result.epg <= result.ci_high


@pytest.mark.parametrize("record", [(1, 3), (3, 2)])
def test_interval_with_ranges_pig(record):
    low, high = _oracle_envelope(PIG, *record, 0.95)
    result = sequential_epg(*record, PIG)
    assert (result.ci_low, result.ci_high) == pytest.approx((low, high), rel=1e-6)


def _chamber(ci):
    return replace(manual_profile(15, recovery=0.74, k=math.inf, recovery_ci=ci),
                   variant="whole_chamber")


def test_corners_are_consistent_for_stage1():
    # with a derived p the mean grid count p mC = rG lam / f1 does not depend on
    # rC: widening the chamber recovery range leaves stage-1 limits (almost) as
    # they are, while stage-2 limits do widen
    grid = builtin_profile("two_grids", "ascaris_suum", "pig")
    slide = builtin_profile("flotation_slide", "ascaris_suum", "pig")
    narrow = SequentialProtocol((grid, _chamber((0.72, 0.76)), slide))
    wide = SequentialProtocol((grid, _chamber((0.55, 0.95)), slide))
    assert narrow.p == wide.p and narrow.has_ranges
    for g in (3, 10):
        a, b = sequential_epg(1, g, narrow), sequential_epg(1, g, wide)
        assert b.ci_low == pytest.approx(a.ci_low, rel=2e-3)
        assert b.ci_high == pytest.approx(a.ci_high, rel=2e-3)
    a, b = sequential_epg(2, 5, narrow), sequential_epg(2, 5, wide)
    assert b.ci_low < a.ci_low * 0.9 and b.ci_high > a.ci_high * 1.1


def test_unsupported_level_with_ranges():
    with pytest.raises(ValueError, match="supported"):
        sequential_epg(1, 3, PIG, conf=0.8)
    with pytest.raises(ValueError, match="supported"):
        protocol_lod(PIG, conf=0.90)
    assert sequential_epg(1, 3, NOMINAL, conf=0.8).ci_low > 0     # no ranges: any level


@pytest.mark.parametrize("args", [(4, 1), ("foo", 1), (None, 1), (True, 1), (1.5, 1),
                                  (1, -1), (1, 2.5), (1, True), (1, "a"), (1, math.nan),
                                  (1, 0), (2, 0), (0, 3), ("negative", 2)])
def test_record_validation(args):
    with pytest.raises(ValueError):
        sequential_epg(*args, NOMINAL)
    with pytest.raises(ValueError):
        record_likelihood(*args, 10.0, NOMINAL)


@pytest.mark.parametrize("conf", [0, 1, -0.1, 1.2, math.nan, True])
def test_conf_validation(conf):
    with pytest.raises(ValueError):
        sequential_epg(1, 3, NOMINAL, conf)
    with pytest.raises(ValueError):
        protocol_lod(NOMINAL, conf)


def test_limits_are_cached():
    sequential_epg(2, 7, NB, 0.95)
    before = _limits.cache_info().hits
    first = sequential_epg(2, 7, NB, 0.95)
    assert _limits.cache_info().hits == before + 1
    assert sequential_epg(2, 7, SequentialProtocol(NB.profiles), 0.95) == first


def test_huge_count_reports_range_error():
    with pytest.raises(ValueError, match="too large"):
        sequential_epg(1, 10 ** 15, NOMINAL)


def _draw_records(protocol, lam, n, rng):
    r_c, k_c, r_s, k_s, p = _params(protocol)
    m_c, m_s = r_c * lam / protocol.factors[1], r_s * lam / protocol.factors[2]

    def draw(mean, k):
        if math.isinf(k):
            return rng.poisson(mean, n)
        return rng.negative_binomial(k, k / (k + mean), n)

    c, s = draw(m_c, k_c), draw(m_s, k_s)
    g = rng.binomial(c, p)
    return [(1, int(gi)) if gi > 0 else (2, int(ci)) if ci > 0 else (3, int(si))
            for gi, ci, si in zip(g, c, s)]


def test_interval_coverage_smoke():
    rng = np.random.default_rng(20261130)
    # PIG: with ranges, the true parameters are the point values
    cases = ((NOMINAL, 30.0, 0.95, 1500), (NB, 60.0, 0.90, 1500),
             (PIG_FIXED, 150.0, 0.95, 1500), (PIG, 20.0, 0.95, 600))
    for protocol, lam, conf, n in cases:
        records = _draw_records(protocol, lam, n, rng)
        limits = {rec: sequential_epg(*rec, protocol, conf) for rec in set(records)}
        covered = sum(limits[rec].ci_low <= lam <= limits[rec].ci_high for rec in records)
        assert covered / n >= conf - 0.015


def _record_table(protocol, lam, floor=1e-12):
    """[(stage, count, probability)] of all records with probability > floor."""
    probs = _oracle(protocol, lam)
    rows = [(0, 0, probs["negative"])]
    for stage, key in ((1, "stage1"), (2, "stage2"), (3, "stage3")):
        rows += [(stage, i, v) for i, v in enumerate(probs[key]) if i > 0 and v > floor]
    return rows


@pytest.mark.parametrize("protocol", [NOMINAL, NB, PIG_FIXED])
@pytest.mark.parametrize("conf", [0.90, 0.95])
def test_exact_coverage_by_enumeration(protocol, conf):
    for lam in (5.0, 40.0, 200.0, 800.0):
        covered = 0.0
        for stage, count, prob in _record_table(protocol, lam):
            r = sequential_epg(stage, count, protocol, conf)
            covered += prob * (r.ci_low <= lam <= r.ci_high)
        assert covered >= conf - 1e-9        # unlisted records count as not covered


def test_stage2_conditional_coverage_at_high_epg():
    # the stage-ordered interval of earlier versions covered about 7% of the
    # stage-2 records here
    lam = 200.0
    covered = total = 0.0
    for stage, count, prob in _record_table(PIG_FIXED, lam):
        if stage == 2:
            r = sequential_epg(2, count, PIG_FIXED)
            total += prob
            covered += prob * (r.ci_low <= lam <= r.ci_high)
    assert total > 0 and covered / total > 0.5


# ------------------------------------------------------------------ detection limits
@pytest.mark.parametrize("q,name", [(0.5, "lod50"), (0.95, "lod95")])
def test_lod_poisson_closed_form(q, name):
    est, low, high = protocol_lod(NOMINAL)[name]
    assert est == pytest.approx(-math.log(1 - q) / (1 / 15 + 1 / 7), rel=1e-9)
    assert low == high == est


@pytest.mark.parametrize("q,name", [(0.5, "lod50"), (0.95, "lod95")])
def test_lod_solves_its_equation_and_beats_the_chamber(q, name):
    for protocol in (NB, PIG):
        est, low, high = protocol_lod(protocol)[name]
        r_c, k_c, r_s, k_s, _ = _params(protocol)
        detected = 1 - _pmf(0, r_c * est / 15, k_c) * _pmf(0, r_s * est / 7, k_s)
        assert detected == pytest.approx(q, abs=1e-9)
        assert est < model_lod(q, 15, r_c, k_c)
        assert low <= est <= high
    assert protocol_lod(NB)[name][1] == protocol_lod(NB)[name][2]       # no ranges
    est, low, high = protocol_lod(PIG)[name]
    assert low < est < high
    assert protocol_lod(PIG, 0.975)[name][2] >= high


def test_lod_independent_of_p():
    assert protocol_lod(NB) == protocol_lod(SequentialProtocol(NB.profiles, p=0.2))


# ------------------------------------------------------------------ reconstruction and check
def test_reference_records():
    r150 = reconstruct_record(150, PIG)
    assert (r150.stage, r150.count) == (1, 3)
    r350 = reconstruct_record(350, PIG)
    assert (r350.stage, r350.count) == (1, 7)
    assert reconstruct_record(1050, PIG).stage == 1
    assert reconstruct_record(1160, PIG) is None and reconstruct_record(25, PIG) is None
    zero = reconstruct_record(0, PIG)
    assert (zero.stage, zero.count, zero.label, zero.factor, zero.epg_hat) == (
        0, 0, "negative", 0.0, 0.0)
    assert zero.max_log_likelihood == 0.0 and zero.p_earlier_empty == 1.0
    assert reconstruct_record(np.float64(150.0), PIG).stage == 1


def test_candidates_and_weights():
    check = check_record(150, PIG)
    assert [(c.stage, c.count) for c in check.candidates] == [(1, 3), (2, 10)]
    assert sum(c.weight for c in check.candidates) == pytest.approx(1.0)
    assert check.best is check.candidates[0] and check.ok and check.flags == ()
    c1, c2 = check.candidates
    assert c2.p_grids_zero == pytest.approx((1 - PIG.p) ** 10) == c2.p_earlier_empty
    assert c1.p_grids_zero is None and c1.p_earlier_empty == 1.0
    assert c1.epg_hat == pytest.approx(150 / PIG.profiles[0].recovery)
    assert c1.factor == 50.0 and c2.factor == 15.0 and c1.label == "two_grids"
    # maximal log likelihood is the log of the record's probability at the estimate
    assert c2.max_log_likelihood == pytest.approx(
        math.log(float(record_likelihood(2, 10, c2.epg_hat, PIG))))
    # weights follow the profile-likelihood rule
    ratio = math.exp(c1.max_log_likelihood - c2.max_log_likelihood)
    assert c1.weight / c2.weight == pytest.approx(ratio)
    assert check.p == PIG.p and check.alpha == DEFAULT_ALPHA and check.stage_given is None


def test_implausible_records_and_p_dependence():
    big = check_record(1995, PIG)
    assert big.best.stage == 2 and big.best.count == 133 and "implausible" in big.flags
    assert big.best.p_earlier_empty == pytest.approx((1 - PIG.p) ** 133)
    assert not big.ok
    twelve = {p: check_record(180, SequentialProtocol(p=p)) for p in (0.41, 0.3, 0.2)}
    assert [(1 - p) ** 12 for p in twelve] == pytest.approx([0.0018, 0.0138, 0.0687], abs=1e-4)
    assert "implausible" in twelve[0.41].flags
    assert twelve[0.3].flags == () and twelve[0.2].flags == ()
    assert "implausible" not in check_record(180, SequentialProtocol(p=0.41), alpha=0.001).flags
    for check in twelve.values():
        assert check.best.stage == 2 and check.best.count == 12


def test_ambiguous_flag():
    protocol = SequentialProtocol(p=0.01)         # grids nearly blind to the chamber
    check = check_record(150, protocol)
    assert "ambiguous" in check.flags and check.ok
    assert check.best.weight < AMBIGUITY_WEIGHT
    # oracle: Poisson pmf at the maximum of each reading
    w1 = poisson.pmf(3, 3.0)
    w2 = poisson.pmf(10, 10.0) * 0.99 ** 10
    assert check.candidates[0].stage == 1
    assert check.candidates[0].weight == pytest.approx(w1 / (w1 + w2))
    assert "ambiguous" not in check_record(150, SequentialProtocol(p=0.3)).flags


def test_not_a_multiple_and_stage_given():
    check = check_record(1160, PIG)
    assert check.flags == ("not_a_multiple",) and check.best is None and check.candidates == ()
    assert not check.ok
    assert check_record(25, PIG, stage=1).flags == ("stage_mismatch",)
    assert check_record(150, PIG, stage=3).flags == ("stage_mismatch",)
    assert check_record(50, PIG, stage=0).flags == ("stage_mismatch",)
    assert check_record(0, PIG, stage=1).flags == ("stage_mismatch",)
    assert check_record(0, PIG, stage="whole_chamber").flags == ("stage_mismatch",)
    ok = check_record(150, PIG, stage="whole_chamber")
    assert [(c.stage, c.count) for c in ok.candidates] == [(2, 10)] and ok.stage_given == 2
    assert check_record(0, PIG, stage=3).best.stage == 0
    assert check_record(0, PIG, stage="negative").best.stage == 0
    assert check_record(0, PIG).flags == () and check_record(0, PIG).ok


def test_stage3_plausibility_uses_plug_in_chamber_zero():
    # Poisson: (3, s) has lam = s / (a + b) and P(C=0) = exp(-s a / (a + b))
    for s in (1, 6):
        c = check_record(7 * s, NOMINAL, stage=3).best
        assert (c.stage, c.count) == (3, s)
        assert c.p_earlier_empty == pytest.approx(math.exp(-s * (1 / 15) / (1 / 15 + 1 / 7)))
    assert "implausible" in check_record(350, NOMINAL, stage=3).flags
    assert "implausible" not in check_record(7, NOMINAL, stage=3).flags


@pytest.mark.parametrize("value", [-1, math.nan, math.inf, True, "150", None, [150]])
def test_check_value_validation(value):
    with pytest.raises(ValueError):
        check_record(value, PIG)


@pytest.mark.parametrize("alpha", [0, 1, -0.1, True, None])
def test_check_alpha_validation(alpha):
    with pytest.raises(ValueError):
        check_record(150, PIG, alpha=alpha)


def test_check_record_stage_validation():
    with pytest.raises(ValueError):
        check_record(150, PIG, stage=7)
    with pytest.raises(TypeError):
        check_record(150, "protocol")


# ------------------------------------------------------------------ round trip of reconstruction
ODD = SequentialProtocol((manual_profile(40, 0.8), manual_profile(12, 0.5),
                          manual_profile(7, 0.4)))          # factors 40, 12, 7


def _unambiguous_records(protocol):
    """(stage, count) pairs whose value count x factor no other stage can produce."""
    out = []
    for j in (1, 2, 3):
        others = [f for i, f in enumerate(protocol.factors, start=1) if i != j]
        for n in range(1, 9):
            value = n * protocol.factors[j - 1]
            if all(abs(value / f - round(value / f)) > 1e-9 for f in others):
                out.append((j, n))
    return out


@pytest.mark.parametrize("protocol", PROTOCOLS + [ODD])
def test_reconstruct_round_trip(protocol):
    records = _unambiguous_records(protocol)
    assert {j for j, _ in records} == {1, 2, 3}
    for stage, count in records:
        value = count * protocol.factors[stage - 1]
        assert len(check_record(value, protocol).candidates) == 1
        best = reconstruct_record(value, protocol)
        assert (best.stage, best.count) == (stage, count)
        assert best.count * best.factor == pytest.approx(value)
        assert best.weight == pytest.approx(1.0)
        assert best.label == protocol.stage_label(stage)
        assert best.epg_hat == pytest.approx(sequential_epg(stage, count, protocol).epg)


@pytest.mark.parametrize("protocol", [NOMINAL, PIG])
def test_stage_given_resolves_ambiguous_value(protocol):
    # 150 = 3 x 50 = 10 x 15: giving the stage selects the reading
    for stage, count in ((1, 3), (2, 10)):
        check = check_record(150, protocol, stage=stage)
        assert [(c.stage, c.count) for c in check.candidates] == [(stage, count)]
        assert check.best.count * check.best.factor == 150.0
    assert reconstruct_record(0, protocol).stage == 0


# ------------------------------------------------------------------ numeric input forms
@pytest.mark.parametrize("value", [105, 105.0, np.int32(105), np.int64(105),
                                   np.float32(105), np.float64(105), Fraction(105, 1)])
def test_check_record_accepts_numeric_forms(value):
    check = check_record(value, NOMINAL)
    assert isinstance(check.value, float) and check.value == 105.0
    assert sorted((c.stage, c.count) for c in check.candidates) == [(2, 7), (3, 15)]
    assert reconstruct_record(value, NOMINAL).stage in (2, 3)


@pytest.mark.parametrize("value", [0, 0.0, np.int64(0), np.float64(0.0), Fraction(0)])
def test_check_record_accepts_zero_forms(value):
    best = check_record(value, NOMINAL).best
    assert (best.stage, best.count) == (0, 0)


def test_check_record_multiple_tolerance():
    # rounding noise within 1e-9 (relative) is accepted, larger deviations are not
    noisy = check_record(15 * (1 + 1e-10), NOMINAL)
    assert [(c.stage, c.count) for c in noisy.candidates] == [(2, 1)]
    best = reconstruct_record(0.1 * 150, NOMINAL)               # 15.000000000000002
    assert (best.stage, best.count) == (2, 1)
    off = check_record(15 * (1 + 1e-6), NOMINAL)
    assert off.best is None and off.flags == ("not_a_multiple",)


# ------------------------------------------------------------------ explicit p with ranges
@pytest.mark.parametrize("protocol", [TOXOCARA, PIG])
@pytest.mark.parametrize("stage, count", [(1, 4), (2, 6)])
def test_explicit_p_with_ranges_stays_fixed_in_the_interval(protocol, stage, count):
    p = 0.3
    fixed = SequentialProtocol(protocol.profiles, p=p)
    assert fixed.has_ranges and fixed.p == p and fixed.p_range(0.975) == (p, p)
    assert len(_oracle_corners(fixed, 0.975)) == 16
    low, high = _oracle_envelope(fixed, stage, count, 0.95)
    result = sequential_epg(stage, count, fixed, 0.95)
    assert result.p == p
    assert result.ci_low == pytest.approx(low, rel=1e-6)
    assert result.ci_high == pytest.approx(high, rel=1e-6)


def test_interval_widens_with_the_level_when_ranges_are_used():
    limits = [sequential_epg(2, 5, TOXOCARA, conf) for conf in (0.90, 0.95, 0.975)]
    assert limits[0].ci_low > limits[1].ci_low > limits[2].ci_low
    assert limits[0].ci_high < limits[1].ci_high < limits[2].ci_high
    with pytest.raises(ValueError, match="supported"):
        sequential_epg(2, 5, TOXOCARA, conf=0.99)


# ------------------------------------------------------------------ explicit p, built-in profiles
@pytest.mark.parametrize("p", [0.2, 0.3, 0.5])
@pytest.mark.parametrize("protocol", [TOXOCARA, PIG])
def test_explicit_p_changes_stage1_only(protocol, p):
    explicit = SequentialProtocol(protocol.profiles, p=p)
    r_c = protocol.profiles[1].recovery
    k_c = protocol.profiles[1].k
    assert explicit.p_source == "given" and explicit.p == p
    assert explicit.profiles == protocol.profiles and explicit != protocol
    # stage 1 estimate f2 g / (p rC); stages 2 and 3 do not depend on p
    assert sequential_epg(1, 4, explicit).epg == pytest.approx(15 * 4 / (p * r_c))
    for stage in (2, 3):
        assert sequential_epg(stage, 4, explicit).epg == pytest.approx(
            sequential_epg(stage, 4, protocol).epg)
    # likelihoods: grid record has mean p mC, chamber record carries (1 - p)^c
    lam, g, c = 300.0, 5, 7
    m_c = r_c * lam / 15
    assert float(record_likelihood(1, g, lam, explicit)) == pytest.approx(
        _pmf(g, p * m_c, k_c))
    assert float(record_likelihood(2, c, lam, explicit)) == pytest.approx(
        _pmf(c, m_c, k_c) * (1 - p) ** c)
    # probabilities sum to one; the negative probability and detection do not depend on p
    probs = stage_probabilities(lam, explicit)
    assert sum(probs.values()) == pytest.approx(1.0)
    assert probs["negative"] == pytest.approx(stage_probabilities(lam, protocol)["negative"])
    assert protocol_detection(lam, explicit) == pytest.approx(protocol_detection(lam, protocol))


def test_explicit_p_check_record_on_builtin_protocol():
    sensitive = SequentialProtocol(species="ascaris_suum", matrix="pig", p=0.2)
    assert sensitive.p == 0.2
    check = check_record(180, sensitive)
    assert check.p == 0.2 and check.best.p_earlier_empty == pytest.approx(0.8 ** 12)
    assert "implausible" not in check.flags
    assert "implausible" in check_record(180, PIG).flags          # derived p = 0.41
