"""Coverage study of the intervals of the sequential reading protocol
(mcmaster_epg.protocol: two grids x50, whole chamber x15, flotation slide x7).
Writes validation/PROTOCOL_REPORT.md (or the file named by PROTOCOL_OUT).

Run from the repository root:  python validation/run_protocol_validation.py

Records (stage reached, count) are generated from the count model of the
protocol: chamber count C ~ NB(rC lam / 15, kC), grid count G | C ~ Bin(C, p),
slide count S ~ NB(rS lam / 7, kS) independent of C; the record is the first
positive stage. The intervals of `sequential_epg` are evaluated with known
parameters, with parameter ranges (true parameters at their point values, at
the corners of the ranges, and drawn from a fresh bootstrap of the spiking
design for every replicate, as in HERD_REPORT.md), for several values of p,
and compared with the plain interval of the stored value count x factor.
Every design has an exact part (all records with probability at least 1e-13
enumerated with scipy.stats, independently of the package) and/or a
simulated part (Monte Carlo draws).

Parallel layout: every simulated cell has its own random generator, and all
random numbers are drawn in the main process in a fixed order. A pool of
processes evaluates only deterministic functions: the bootstrap refits of the
profiles (fixed seeds) and the interval of every record needed, in chunks of
fixed size. The report is therefore the same for any number of processes.
Processes: WORKERS, else SLURM_CPUS_PER_TASK, else the CPUs available here (at
most 8), else 2.

Environment variables: SIM_SCALE (default 1) multiplies the numbers of
simulated replicates; PROTOCOL_N_BOOT (default 1000) is the number of
bootstrap refits per profile; WORKERS sets the number of processes;
PROTOCOL_OUT names the report file.
"""

from dataclasses import replace
import math
from multiprocessing import Pool
import os
from pathlib import Path
import sys
import time

# one BLAS thread per process (the pool provides the parallelism); set
# before numpy is imported, so that the workers inherit it
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402
from scipy.stats import nbinom, poisson  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mcmaster_epg import (SequentialProtocol, estimate_epg, expected_recorded_epg,  # noqa: E402
                          recorded_epg_bias, sequential_epg)
from mcmaster_epg import validation_data as vd  # noqa: E402
from mcmaster_epg.counts import bootstrap_count_model, fitted_counts  # noqa: E402

OUT = Path(__file__).resolve().parent / "PROTOCOL_REPORT.md"
if os.environ.get("PROTOCOL_OUT"):
    OUT = Path(os.environ["PROTOCOL_OUT"])
SEED = 2028
# SIM_SCALE multiplies the numbers of simulated replicates, e.g. SIM_SCALE=4
# on a cluster node, or 0.05 for a quick smoke run (every number at least 1)
SCALE = float(os.environ.get("SIM_SCALE", 1))
N_BOOT = int(os.environ.get("PROTOCOL_N_BOOT", 1000))


def scaled(base):
    return max(1, round(base * SCALE))


N_K = scaled(20000)       # replicates per cell, design K (and N)
N_R = scaled(20000)       # replicates per cell, design R
N_B = scaled(50000)       # replicates per cell, design B
FACTORS = (50.0, 15.0, 7.0)
F1, F2, F3 = FACTORS
P_CAP = 1.0 - 1e-9
EPS = 1e-13
REL = 1e-9
Z_MAX = 4.5
N_STAGE_MIN = 400         # replicates in a stage for a simulated conditional coverage
LAMS = (2, 5, 10, 25, 50, 100, 200, 400, 800)
CONFS = (0.90, 0.95, 0.975)
CONF_LABEL = {0.90: "0.90", 0.95: "0.95", 0.975: "0.975"}
LAMS_CORNER = (5, 25, 100, 400)
LAMS_P = (10, 50, 200)
P_VALUES = (None, 0.3, 0.4, 0.5)
VARIANTS = ("two_grids", "whole_chamber", "flotation_slide")
# (report name, species, matrix); the nominal protocol has no ranges
PROTOCOLS = (("nominal", None, "dog"),
             ("T. canis, dog", "toxocara_canis", "dog"),
             ("Trichuris, dog", "trichuris", "dog"),
             ("A. suum, dog", "ascaris_suum", "dog"),
             ("A. suum, pig", "ascaris_suum", "pig"))
BUILTIN = PROTOCOLS[1:]
P_PROTOCOLS = (PROTOCOLS[4], PROTOCOLS[1])
CORNERS = ("K1 low", "K2 high", "K3 p low", "K4 p high")
# monotonicity set: largest count per stage
MONO = {1: 40, 2: 40, 3: 15}
# stages 1 and 2: strictly increasing limits up to this count, non-decreasing above
MONO_STRICT = 20
STANDARD = ((0, 0), (1, 1), (1, 3), (1, 10), (2, 1), (2, 3), (2, 5), (2, 9), (2, 12),
            (2, 20), (3, 1), (3, 3))
CHUNK_RANGES = 8
CHUNK_KNOWN = 64


def processes():
    """Worker processes: WORKERS, else the CPUs of the Slurm job, else the
    CPUs available here (at most 8, so that a laptop or login node stays
    usable), else 2."""
    if os.environ.get("WORKERS"):
        return max(1, int(os.environ["WORKERS"]))
    if os.environ.get("SLURM_CPUS_PER_TASK"):
        return max(1, int(os.environ["SLURM_CPUS_PER_TASK"]))
    try:
        n = len(os.sched_getaffinity(0))
    except AttributeError:          # not available on Windows and macOS
        n = os.cpu_count()
    return min(n, 8) if n else 2


# ---------------------------------------------------------------- protocols
_PROT = {}


def make_protocol(spec):
    """Protocol of a specification (species, matrix, ranges, p): species None
    is the nominal protocol; ranges False removes the parameter ranges (same
    point parameters); p None derives p from the profiles. Cached per process."""
    if spec not in _PROT:
        species, matrix, ranges, p = spec
        base = SequentialProtocol(species=species, matrix=matrix)
        if ranges and p is None:
            prot = base
        else:
            profiles = (base.profiles if ranges else
                        [replace(q, percentiles=(), recovery_q=(), k_q=()) for q in base.profiles])
            prot = SequentialProtocol(list(profiles), p=p)
        _PROT[spec] = prot
    return _PROT[spec]


def known(sp, mx, p=None):
    return (sp, mx, False, p)


def ranged(sp, mx):
    return (sp, mx, True, None)


def point_theta(sp, mx):
    """(rC, kC, rS, kS, p) at the point values of a protocol."""
    prot = make_protocol(known(sp, mx))
    chamber, slide = prot.profiles[1], prot.profiles[2]
    return (chamber.recovery, chamber.k, slide.recovery, slide.k, prot.p)


def corner_thetas(sp, mx, conf):
    """Corner truths K1 to K4 at level 1 - (1 - conf) / 2."""
    profiles = make_protocol(ranged(sp, mx)).profiles
    level = 1 - (1 - conf) / 2
    (g_lo, g_hi), _ = profiles[0].ranges(level)
    (c_lo, c_hi), (kc_lo, kc_hi) = profiles[1].ranges(level)
    (s_lo, s_hi), (ks_lo, ks_hi) = profiles[2].ranges(level)
    rows = ((g_lo, c_lo, kc_lo, s_lo, ks_lo),
            (g_hi, c_hi, kc_hi, s_hi, ks_hi),
            (g_lo, c_hi, kc_lo, s_lo, ks_lo),
            (g_hi, c_lo, kc_lo, s_hi, ks_lo))
    return [(r_c, k_c, r_s, k_s, min((F2 / F1) * r_g / r_c, P_CAP))
            for r_g, r_c, k_c, r_s, k_s in rows]


def fmt_p(p):
    return "derived" if p is None else f"{p:g}"


def spec_name(spec):
    species, matrix, ranges, p = spec
    name = next(q[0] for q in PROTOCOLS if q[1:] == (species, matrix))
    return f"{name} ({'ranges' if ranges else 'known'}, p {fmt_p(p)})"


# ---------------------------------------------------------------- exact part
def _dist(mean, k):
    return poisson(mean) if math.isinf(k) else nbinom(k, k / (k + mean))


def enumerate_records(theta, lam):
    """All records with probability >= EPS: (stages, counts, probabilities,
    omitted mass). Independent of the package (scipy.stats pmfs)."""
    r_c, k_c, r_s, k_s, p = theta
    m_c, m_s = r_c * lam / F2, r_s * lam / F3
    d_c, d_g, d_s = _dist(m_c, k_c), _dist(p * m_c, k_c), _dist(m_s, k_s)

    def upto(d):
        return np.arange(1, int(d.isf(EPS)) + 3)

    g, c, s = upto(d_g), upto(d_c), upto(d_s)
    p_c0 = float(d_c.pmf(0))
    probs = np.concatenate([d_g.pmf(g), d_c.pmf(c) * (1 - p) ** c, p_c0 * d_s.pmf(s),
                            [p_c0 * float(d_s.pmf(0))]])
    stages = np.concatenate([np.full(g.size, 1), np.full(c.size, 2), np.full(s.size, 3), [0]])
    counts = np.concatenate([g, c, s, [0]])
    keep = probs >= EPS
    probs = probs[keep]
    return (stages[keep].astype(np.int64), counts[keep].astype(np.int64), probs,
            max(0.0, 1.0 - float(probs.sum())))


# ---------------------------------------------------------------- simulated part
def draw_nb(rng, mean, k, size):
    """NB(mean, k) draws (k may be infinite: Poisson); mean, k scalars or arrays."""
    mean = np.broadcast_to(np.asarray(mean, float), (size,))
    k = np.broadcast_to(np.asarray(k, float), (size,))
    out = np.empty(size, dtype=np.int64)
    inf = np.isinf(k)
    if inf.any():
        out[inf] = rng.poisson(mean[inf])
    if (~inf).any():
        kk, mm = k[~inf], mean[~inf]
        out[~inf] = rng.negative_binomial(kk, kk / (kk + mm))
    return out


def draw_cell(rng, n, lam, theta=None, boots=None):
    """Records of n replicates, compressed: (stages, counts, numbers, capped).
    With `boots` (grid, chamber, slide bootstrap arrays) every replicate gets
    its own parameters; `capped` counts the replicates with p capped."""
    capped = 0
    if boots is not None:
        b_g, b_c, b_s = boots
        i_g = rng.integers(len(b_g), size=n)
        i_c = rng.integers(len(b_c), size=n)
        i_s = rng.integers(len(b_s), size=n)
        r_g, r_c, k_c = b_g[i_g, 0], b_c[i_c, 0], b_c[i_c, 1]
        r_s, k_s = b_s[i_s, 0], b_s[i_s, 1]
        p_raw = (F2 / F1) * r_g / r_c
        capped = int(np.count_nonzero(p_raw > P_CAP))
        p = np.minimum(p_raw, P_CAP)
    else:
        r_c, k_c, r_s, k_s, p = theta
    m_c, m_s = r_c * lam / F2, r_s * lam / F3
    c = draw_nb(rng, m_c, k_c, n)
    g = rng.binomial(c, p)
    s = draw_nb(rng, m_s, k_s, n)
    stage = np.where(g > 0, 1, np.where(c > 0, 2, np.where(s > 0, 3, 0))).astype(np.int64)
    count = np.where(g > 0, g, np.where(c > 0, c, np.where(s > 0, s, 0))).astype(np.int64)
    codes, numbers = np.unique(stage * 10 ** 9 + count, return_counts=True)
    return codes // 10 ** 9, codes % 10 ** 9, numbers, capped


# ---------------------------------------------------------------- pool tasks
def bootstrap_task(key):
    return bootstrap_count_model(fitted_counts(*key), vd.LEVELS, vd.N_REPLICATES,
                                 n_boot=N_BOOT, seed=SEED + 1)


def table_task(task):
    spec, conf, records = task
    prot = make_protocol(spec)
    out = []
    for s, c in records:
        r = sequential_epg(s, c, prot, conf)
        out.append((float(r.epg), float(r.ci_low), float(r.ci_high)))
    return out


# ---------------------------------------------------------------- evaluation
TABLE = {}
PLAIN = {}


def evaluate(stages, counts, weights, spec, conf, lam, plain=False):
    """Weighted summary of the intervals of some records (weights:
    probabilities, or numbers of replicates / n)."""
    if plain:
        rows = [PLAIN[(conf, int(s), int(c))] for s, c in zip(stages, counts)]
    else:
        rows = [TABLE[(spec, conf, int(s), int(c))] for s, c in zip(stages, counts)]
    arr = np.array(rows, dtype=float).reshape(-1, 3)
    est, lo, hi = arr[:, 0], arr[:, 1], arr[:, 2]
    w = np.asarray(weights, float)
    cov = (lo <= lam) & (lam <= hi)
    width = hi - lo
    v = counts * np.array([0.0, F1, F2, F3])[stages]
    out = {"cov": float(np.sum(w * cov)), "width": float(np.sum(w * width)),
           "epg": float(np.sum(w * est)), "v": float(np.sum(w * v)),
           "v2": float(np.sum(w * v * v)), "share": [], "covs": [], "widths": []}
    for st in range(4):
        m = stages == st
        out["share"].append(float(np.sum(w[m])))
        out["covs"].append(float(np.sum(w[m] * cov[m])))
        out["widths"].append(float(np.sum(w[m] * width[m])))
    return out


def cond(res, st):
    """Conditional coverage of a stage (None when the share is below 1e-6)."""
    share = res["share"][st]
    return res["covs"][st] / share if share >= 1e-6 else None


def stage_width(res, st):
    share = res["share"][st]
    return res["widths"][st] / share if share >= 1e-6 else None


def sim_eval(cell, spec, conf, lam, plain=False):
    stages, counts, numbers, _ = cell
    n = int(numbers.sum())
    res = evaluate(stages, counts, numbers / n, spec, conf, lam, plain)
    res["n"] = n
    res["ns"] = [int(numbers[stages == st].sum()) for st in range(4)]
    return res


def se(c, n):
    return math.sqrt(max(c * (1 - c), 1.0 / n) / n)


def f4(x):
    return "-" if x is None else f"{x:.4f}"


def f1(x):
    return "-" if x is None else f"{x:.1f}"


class Criterion:
    """Worst case of a criterion over its cells."""

    def __init__(self, ident, text, kind="ge"):
        self.ident, self.text, self.kind = ident, text, kind
        self.cells = 0
        self.worst = None
        self.where = "-"
        self.violations = 0

    def margin(self, value, where):
        """A margin (>= 0 passes) for one cell."""
        self.cells += 1
        if self.worst is None or value < self.worst or (isinstance(value, float) and math.isnan(value)):
            self.worst, self.where = value, where

    def count(self, bad, where):
        """A cell that passes or violates (counting criteria)."""
        self.cells += 1
        if bad:
            self.violations += 1
            if self.where == "-":
                self.where = where

    @property
    def status(self):
        if self.cells == 0:
            return "not evaluated"
        if self.kind == "count":
            return "PASS" if self.violations == 0 else "FAIL"
        return "PASS" if self.worst is not None and self.worst >= 0 else "FAIL"

    def worst_text(self):
        if self.cells == 0:
            return "-"
        if self.kind == "count":
            return f"{self.violations} violations"
        return f"{self.worst:+.4g}"


def main():
    start = time.perf_counter()

    def elapsed():
        return f"{time.perf_counter() - start:.0f} s"

    n_proc = processes()
    print(f"SIM_SCALE {SCALE:g}, PROTOCOL_N_BOOT {N_BOOT}, {n_proc} processes; "
          f"replicates per cell K {N_K}, R {N_R}, B {N_B}", flush=True)
    boot_keys = [(sp, mx, v) for _, sp, mx in BUILTIN for v in VARIANTS]
    with Pool(n_proc) as pool:
        boot_async = pool.map_async(bootstrap_task, boot_keys, chunksize=1)

        # exact enumerations (main process, while the pool fits the bootstraps)
        ex_k = {(i, lam): enumerate_records(point_theta(sp, mx), lam)
                for i, (_, sp, mx) in enumerate(PROTOCOLS) for lam in LAMS}
        corners = {(i, conf): corner_thetas(sp, mx, conf)
                   for i, (_, sp, mx) in enumerate(PROTOCOLS) if sp is not None for conf in CONFS}
        ex_c = {(i, conf, j, lam): enumerate_records(corners[(i, conf)][j], lam)
                for (i, conf) in corners for j in range(len(CORNERS)) for lam in LAMS_CORNER}
        p_true = {}
        for name, sp, mx in P_PROTOCOLS:
            rc, kc, rs, ks, p_derived = point_theta(sp, mx)
            p_true[name] = [p_derived if p is None else p for p in P_VALUES]
        ex_p = {}
        for name, sp, mx in P_PROTOCOLS:
            rc, kc, rs, ks, _ = point_theta(sp, mx)
            for lam in LAMS_P:
                for t, pt in enumerate(p_true[name]):
                    ex_p[(name, lam, t)] = enumerate_records((rc, kc, rs, ks, pt), lam)

        # simulated cells, in the fixed order of the designs: K = 1, R = 2
        sim_k, sim_r, sim_b = {}, {}, {}
        idx = 0
        for i, (_, sp, mx) in enumerate(PROTOCOLS):
            theta = point_theta(sp, mx)
            for lam in LAMS:
                rng = np.random.default_rng(SEED + 100000 * 1 + idx)
                sim_k[(i, lam)] = draw_cell(rng, N_K, lam, theta=theta)
                idx += 1
        idx = 0
        for i, (_, sp, mx) in enumerate(PROTOCOLS):
            if sp is None:
                continue
            theta = point_theta(sp, mx)
            for lam in LAMS:
                rng = np.random.default_rng(SEED + 100000 * 2 + idx)
                sim_r[(i, lam)] = draw_cell(rng, N_R, lam, theta=theta)
                idx += 1
        boots = dict(zip(boot_keys, boot_async.get()))
        print(f"bootstraps ({len(boot_keys)} x {N_BOOT}) done after {elapsed()}", flush=True)
        # design B = 3: parameters from the bootstraps for every replicate
        idx = 0
        for i, (_, sp, mx) in enumerate(PROTOCOLS):
            if sp is None:
                continue
            arrays = tuple(boots[(sp, mx, v)] for v in VARIANTS)
            for lam in LAMS:
                rng = np.random.default_rng(SEED + 100000 * 3 + idx)
                sim_b[(i, lam)] = draw_cell(rng, N_B, lam, boots=arrays)
                idx += 1
        print(f"draws done after {elapsed()}", flush=True)

        # records needed per (analysis spec, conf)
        need = {}

        def add(spec, conf, stages, counts):
            bucket = need.setdefault((spec, conf), set())
            bucket.update(zip(stages.tolist(), counts.tolist()))

        mono = [(st, c) for st in (1, 2, 3) for c in range(1, MONO[st] + 1)]
        for i, (_, sp, mx) in enumerate(PROTOCOLS):
            specs = [known(sp, mx)] + ([ranged(sp, mx)] if sp is not None else [])
            for spec in specs:
                for conf in CONFS:
                    bucket = need.setdefault((spec, conf), set())
                    bucket.update(mono)
                    bucket.update(STANDARD)
                    for lam in LAMS:
                        add(spec, conf, *ex_k[(i, lam)][:2])
                        if spec[2]:
                            add(spec, conf, *sim_r[(i, lam)][:2])
                            add(spec, conf, *sim_b[(i, lam)][:2])
                        else:
                            add(spec, conf, *sim_k[(i, lam)][:2])
            if sp is not None:
                for conf in CONFS:
                    for j in range(len(CORNERS)):
                        for lam in LAMS_CORNER:
                            add(ranged(sp, mx), conf, *ex_c[(i, conf, j, lam)][:2])
        for name, sp, mx in P_PROTOCOLS:
            for p_a in P_VALUES:
                for lam in LAMS_P:
                    for t in range(len(P_VALUES)):
                        add(known(sp, mx, p_a), 0.95, *ex_p[(name, lam, t)][:2])
        for key in need:
            need[key].add((0, 0))

        # interval tables in the pool: slow specs (with ranges) first
        tasks = []
        for (spec, conf), recs in sorted(need.items(), key=lambda kv: not kv[0][0][2]):
            recs = sorted(recs)
            size = CHUNK_RANGES if spec[2] else CHUNK_KNOWN
            for j in range(0, len(recs), size):
                tasks.append((spec, conf, recs[j:j + size]))
        n_records = sum(len(r) for r in need.values())
        n_ranges = sum(len(r) for (spec, _), r in need.items() if spec[2])
        print(f"{len(tasks)} interval tasks ({n_records} records, {n_ranges} with ranges) on "
              f"{n_proc} processes, after {elapsed()}", flush=True)
        parts = pool.map(table_task, tasks, chunksize=1)
    print(f"interval tables done after {elapsed()}", flush=True)
    for (spec, conf, recs), part in zip(tasks, parts):
        for (s, c), row in zip(recs, part):
            TABLE[(spec, conf, s, c)] = row
    # plain intervals of the stored value (main process)
    plain_need = set()
    for (spec, conf), recs in need.items():
        if not spec[2] and spec[3] is None:
            plain_need.update((conf, s, c) for s, c in recs)
    for conf, s, c in sorted(plain_need):
        f = FACTORS[s - 1] if s else F3
        r = estimate_epg(c, f, conf)
        PLAIN[(conf, s, c)] = (c * f if s else 0.0, float(r.ci_low), float(r.ci_high))

    # ------------------------------------------------------------ evaluation
    omitted = [e[3] for e in ex_k.values()] + [e[3] for e in ex_c.values()] + \
        [e[3] for e in ex_p.values()]
    max_omitted = max(omitted)

    def exact(e, spec, conf, lam, plain=False):
        res = evaluate(e[0], e[1], e[2], spec, conf, lam, plain)
        res["omitted"] = e[3]
        return res

    K, KS, R, RS, B, C, P, N, NS = {}, {}, {}, {}, {}, {}, {}, {}, {}
    for i, (_, sp, mx) in enumerate(PROTOCOLS):
        for lam in LAMS:
            for conf in CONFS:
                K[(i, lam, conf)] = exact(ex_k[(i, lam)], known(sp, mx), conf, lam)
                KS[(i, lam, conf)] = sim_eval(sim_k[(i, lam)], known(sp, mx), conf, lam)
                N[(i, lam, conf)] = exact(ex_k[(i, lam)], None, conf, lam, plain=True)
                NS[(i, lam, conf)] = sim_eval(sim_k[(i, lam)], None, conf, lam, plain=True)
                if sp is not None:
                    R[(i, lam, conf)] = exact(ex_k[(i, lam)], ranged(sp, mx), conf, lam)
                    RS[(i, lam, conf)] = sim_eval(sim_r[(i, lam)], ranged(sp, mx), conf, lam)
                    B[(i, lam, conf)] = sim_eval(sim_b[(i, lam)], ranged(sp, mx), conf, lam)
    for (i, conf, j, lam), e in ex_c.items():
        sp, mx = PROTOCOLS[i][1:]
        C[(i, conf, j, lam)] = exact(e, ranged(sp, mx), conf, lam)
    for name, sp, mx in P_PROTOCOLS:
        for a, p_a in enumerate(P_VALUES):
            for lam in LAMS_P:
                for t in range(len(P_VALUES)):
                    P[(name, a, lam, t)] = exact(ex_p[(name, lam, t)], known(sp, mx, p_a), 0.95, lam)
    capped = {i: sum(sim_b[(i, lam)][3] for lam in LAMS) for i in range(1, len(PROTOCOLS))}
    pname = [p[0] for p in PROTOCOLS]

    def cell(i, lam, conf, stage=None):
        text = f"{pname[i]}, lam {lam}, conf {CONF_LABEL[conf]}"
        return text if stage is None else text + f", stage {stage}"

    # ------------------------------------------------------------ criteria
    crit = {
        "C1": Criterion("C1", "Exact marginal coverage + omitted mass, design K, >= conf"),
        "C2": Criterion("C2", "Exact marginal coverage + omitted mass, design R, >= conf"),
        "C3": Criterion("C3", "Exact coverage + omitted mass at the corners, design C, >= (1 + conf)/2"),
        "C4": Criterion("C4", "Simulated against exact coverage, designs K and R (marginal; stages "
                        f"with n_s >= {N_STAGE_MIN}), abs z <= {Z_MAX:g}"),
        "C5": Criterion("C5", "Simulated marginal coverage, design B, >= conf - 3 sqrt(conf (1 - conf) / R)"),
        "C6": Criterion("C6", "Exact conditional coverage, design K: >= conf - 0.05 (share >= 0.20), "
                        ">= 0.60 (share in [0.10, 0.20))"),
        "C7": Criterion("C7", "Conditional coverage with ranges, design R exact (share >= 0.10) and "
                        f"design B simulated (share >= 0.10, n_s >= {N_STAGE_MIN}), >= 0.60"),
        "C8": Criterion("C8", "Design K: expected_recorded_epg against the exact mean of v (rel diff "
                        f"<= 1e-7) and simulated mean of v against exact (abs z <= {Z_MAX:g}); "
                        "margin: smaller of the two, each scaled to its threshold"),
        "C9": Criterion("C9", "Design P, analysis p = true p: exact coverage + omitted mass >= 0.95"),
        "C10": Criterion("C10", "Every record in the tables: ci_low <= epg <= ci_high, no failed lookup",
                         "count"),
        "C11": Criterion("C11", "Monotone limits, designs K and R specs: stages 1 and 2 strictly "
                         f"increasing for counts 1..{MONO_STRICT}, non-decreasing for counts "
                         f"{MONO_STRICT + 1}..40; stage 3 non-decreasing (1..15)", "count"),
        "C12": Criterion("C12", "Design K: ci_low / epg of the record (2, 9) >= 0.10"),
    }
    c4_parts = [0, 0]
    c7_parts = [0, 0]
    c8_detail = {"rel": (0.0, "-"), "z": (0.0, "-")}
    for i, (_, sp, mx) in enumerate(PROTOCOLS):
        for lam in LAMS:
            for conf in CONFS:
                k, ks = K[(i, lam, conf)], KS[(i, lam, conf)]
                crit["C1"].margin(k["cov"] + k["omitted"] - (conf - 1e-9), cell(i, lam, conf))
                designs = [(k, ks)]
                if sp is not None:
                    r = R[(i, lam, conf)]
                    crit["C2"].margin(r["cov"] + r["omitted"] - (conf - 1e-9), cell(i, lam, conf))
                    designs.append((r, RS[(i, lam, conf)]))
                for ex, sm in designs:
                    z = (sm["cov"] - ex["cov"]) / se(ex["cov"], sm["n"])
                    crit["C4"].margin(Z_MAX - abs(z), cell(i, lam, conf) +
                                      (" (ranges)" if ex is not k else ""))
                    c4_parts[0] += 1
                    for st in (1, 2, 3):
                        ce = cond(ex, st)
                        if ce is None or sm["ns"][st] < N_STAGE_MIN:
                            continue
                        cs = sm["covs"][st] / sm["share"][st]
                        z = (cs - ce) / se(ce, sm["ns"][st])
                        crit["C4"].margin(Z_MAX - abs(z), cell(i, lam, conf, st) +
                                          (" (ranges)" if ex is not k else ""))
                        c4_parts[1] += 1
                for st in (1, 2, 3):
                    share = k["share"][st]
                    if share >= 0.10:
                        value = min(1.0, (k["covs"][st] + k["omitted"]) / share)
                        thr = conf - 0.05 if share >= 0.20 else 0.60
                        crit["C6"].margin(value - thr, cell(i, lam, conf, st))
                if sp is not None:
                    r, b = R[(i, lam, conf)], B[(i, lam, conf)]
                    n = b["n"]
                    crit["C5"].margin(b["cov"] - (conf - 3 * math.sqrt(conf * (1 - conf) / n)),
                                      cell(i, lam, conf))
                    for st in (1, 2, 3):
                        if r["share"][st] >= 0.10:
                            value = min(1.0, (r["covs"][st] + r["omitted"]) / r["share"][st])
                            crit["C7"].margin(value - 0.60, cell(i, lam, conf, st) + " (R)")
                            c7_parts[0] += 1
                        if b["share"][st] >= 0.10 and b["ns"][st] >= N_STAGE_MIN:
                            crit["C7"].margin(b["covs"][st] / b["share"][st] - 0.60,
                                              cell(i, lam, conf, st) + " (B)")
                            c7_parts[1] += 1
            # C8 at one conf (v does not depend on conf)
            k, ks = K[(i, lam, 0.95)], KS[(i, lam, 0.95)]
            analytic = float(expected_recorded_epg(lam, make_protocol(known(sp, mx))))
            rel = abs(analytic - k["v"]) / k["v"]
            sd_v = math.sqrt(max(k["v2"] - k["v"] ** 2, 0.0))
            z = (ks["v"] - k["v"]) / (sd_v / math.sqrt(ks["n"])) if sd_v > 0 else 0.0
            m_rel, m_z = (1e-7 - rel) / 1e-7, (Z_MAX - abs(z)) / Z_MAX
            if c8_detail["rel"][1] == "-" or rel > c8_detail["rel"][0]:
                c8_detail["rel"] = (rel, f"{pname[i]}, lam {lam}")
            if c8_detail["z"][1] == "-" or abs(z) > c8_detail["z"][0]:
                c8_detail["z"] = (abs(z), f"{pname[i]}, lam {lam}")
            crit["C8"].margin(min(m_rel, m_z), f"{pname[i]}, lam {lam}")
    for (i, conf, j, lam), c in C.items():
        crit["C3"].margin(c["cov"] + c["omitted"] - ((1 + conf) / 2 - 1e-9),
                          f"{pname[i]}, {CORNERS[j]}, lam {lam}, conf {CONF_LABEL[conf]}")
    for name, sp, mx in P_PROTOCOLS:
        for a in range(len(P_VALUES)):
            for lam in LAMS_P:
                res = P[(name, a, lam, a)]
                crit["C9"].margin(res["cov"] + res["omitted"] - (0.95 - 1e-9),
                                  f"{name}, p {fmt_p(P_VALUES[a])}, lam {lam}")
    for (spec, conf), recs in need.items():
        for s, c in sorted(recs):
            row = TABLE.get((spec, conf, s, c))
            where = f"{spec_name(spec)}, conf {CONF_LABEL[conf]}, record ({s}, {c})"
            if row is None or not all(math.isfinite(x) for x in row):
                crit["C10"].count(True, where)
                continue
            est, lo, hi = row
            crit["C10"].count(lo > est + REL * abs(est) or est > hi + REL * abs(hi), where)
    for i, (_, sp, mx) in enumerate(PROTOCOLS):
        specs = [known(sp, mx)] + ([ranged(sp, mx)] if sp is not None else [])
        for spec in specs:
            for conf in CONFS:
                for st in (1, 2, 3):
                    rows = np.array([TABLE[(spec, conf, st, c)] for c in range(1, MONO[st] + 1)])
                    bad = False
                    for col in (1, 2):
                        x = rows[:, col]
                        # step from count j + 1 to j + 2 is x[j] -> x[j + 1]
                        strict = np.arange(x.size - 1) + 2 <= (MONO_STRICT if st < 3 else 0)
                        up, tol = x[1:] - x[:-1], REL * np.abs(x[:-1])
                        bad |= bool(np.any(np.where(strict, up <= tol, up < -tol)))
                    kind = "ranges" if spec[2] else "known"
                    crit["C11"].count(bad, f"{pname[i]} ({kind}), conf {CONF_LABEL[conf]}, stage {st}")
            if not spec[2]:
                for conf in CONFS:
                    est, lo, _ = TABLE[(spec, conf, 2, 9)]
                    crit["C12"].margin(lo / est - 0.10, f"{pname[i]}, conf {CONF_LABEL[conf]}")
    failed = [c.ident for c in crit.values() if c.status == "FAIL"]
    overall = "PASS" if not failed else f"FAIL ({', '.join(failed)})"

    # ------------------------------------------------------------ report
    lines = []

    def w(text=""):
        lines.append(text)

    w("# Validation of the sequential protocol intervals")
    w()
    w("Records of the sequential reading protocol (two grids x50, whole chamber x15, flotation "
      "slide x7; the record is the first positive stage) are generated from its count model: "
      "chamber count C ~ NB(rC lam / 15, kC), grid count G | C ~ Bin(C, p), slide count "
      "S ~ NB(rS lam / 7, kS), independent of C. The intervals of `sequential_epg` are evaluated "
      "with known parameters, with parameter ranges (true parameters at their point values, at the "
      "corners of the ranges and drawn from a fresh bootstrap of the spiking design for every "
      "replicate), for several values of p, and against the plain interval of the stored value "
      "count x factor. Exact values sum the probabilities of all records with probability at least "
      f"{EPS:g}; simulated values come from Monte Carlo draws. SIM_SCALE {SCALE:g}: {N_K} replicates "
      f"per cell in design K, {N_R} in design R, {N_B} in design B; bootstrap of {N_BOOT} refits "
      "per profile. Generated by `validation/run_protocol_validation.py`.")
    w()

    w("## 0. Summary of criteria")
    w()
    w(f"Overall: {overall}")
    w()
    w("| ID | Criterion | Cells | Worst margin | Worst cell | Status |")
    w("|---|---|---:|---:|---|---|")
    for c in crit.values():
        w(f"| {c.ident} | {c.text} | {c.cells} | {c.worst_text()} | {c.where} | {c.status} |")
    w()
    w(f"- C4: {c4_parts[0]} marginal cells and {c4_parts[1]} stage cells; C7: {c7_parts[0]} "
      f"exact stage cells (design R) and {c7_parts[1]} simulated stage cells (design B).")
    w(f"- C8: largest relative difference {c8_detail['rel'][0]:.3g} ({c8_detail['rel'][1]}); "
      f"largest abs z {c8_detail['z'][0]:.3g} ({c8_detail['z'][1]}).")
    w()

    w("## 1. Known parameters: marginal coverage")
    w()
    w("Design K: true and analysis parameters at the point values of the protocol, no ranges.")
    w()
    w("| Protocol | lam | Exact 0.90 | Exact 0.95 | Exact 0.975 | Simulated 0.90 | Simulated 0.95 | Simulated 0.975 |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|")
    for i in range(len(PROTOCOLS)):
        for lam in LAMS:
            ex = " | ".join(f4(K[(i, lam, conf)]["cov"]) for conf in CONFS)
            sm = " | ".join(f4(KS[(i, lam, conf)]["cov"]) for conf in CONFS)
            w(f"| {pname[i]} | {lam} | {ex} | {sm} |")
    w()
    for conf in CONFS:
        i, lam = min(((i, lam) for i in range(len(PROTOCOLS)) for lam in LAMS),
                     key=lambda x: K[(x[0], x[1], conf)]["cov"])
        w(f"- Lowest exact coverage at conf {CONF_LABEL[conf]}: {K[(i, lam, conf)]['cov']:.4f} "
          f"({pname[i]}, lam {lam}).")
    w(f"- Simulated replicates per cell: {N_K} (the same records for the three levels).")
    w()

    w("## 2. Known parameters: coverage conditional on the stage reached")
    w()
    w("Exact values, design K. Share: probability of the stage; coverage: coverage among the "
      "records of that stage (\"-\" when the share is below 1e-6).")
    for conf in CONFS:
        w()
        w(f"### Confidence {CONF_LABEL[conf]}")
        w()
        w("| Protocol | lam | Stage 1 share | Stage 1 coverage | Stage 2 share | Stage 2 coverage | "
          "Stage 3 share | Stage 3 coverage | Negative share |")
        w("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for i in range(len(PROTOCOLS)):
            for lam in LAMS:
                k = K[(i, lam, conf)]
                parts = []
                for st in (1, 2, 3):
                    parts += [f4(k["share"][st]), f4(cond(k, st))]
                w(f"| {pname[i]} | {lam} | {' | '.join(parts)} | {f4(k['share'][0])} |")
        w()
        for floor in (0.20, 0.10, 0.05):
            best = None
            for i in range(len(PROTOCOLS)):
                for lam in LAMS:
                    k = K[(i, lam, conf)]
                    for st in (1, 2, 3):
                        if k["share"][st] >= floor:
                            v = cond(k, st)
                            if best is None or v < best[0]:
                                best = (v, i, lam, st)
            if best is None:
                w(f"- Lowest conditional coverage, stages with share >= {floor:.2f}: none.")
            else:
                w(f"- Lowest conditional coverage, stages with share >= {floor:.2f}: {best[0]:.4f} "
                  f"({pname[best[1]]}, lam {best[2]}, stage {best[3]}).")

    w()
    w("## 3. Known parameters: width of the intervals")
    w()
    w("Exact mean width (ci_high - ci_low), design K; the stage columns are the mean widths "
      "among the records of each stage at conf 0.95.")
    w()
    w("| Protocol | lam | Mean width 0.90 | Mean width 0.95 | Mean width 0.975 | Stage 1 | Stage 2 | Stage 3 | Negative |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for i in range(len(PROTOCOLS)):
        for lam in LAMS:
            widths = " | ".join(f1(K[(i, lam, conf)]["width"]) for conf in CONFS)
            k = K[(i, lam, 0.95)]
            stages = " | ".join(f1(stage_width(k, st)) for st in (1, 2, 3, 0))
            w(f"| {pname[i]} | {lam} | {widths} | {stages} |")
    w()

    w("## 4. Parameter ranges, true parameters at their point values")
    w()
    w("Design R: analysis with the built-in ranges, truth at the point values. Stage coverages "
      "exact at conf 0.95; width ratio: exact mean width with ranges / exact mean width with known "
      "parameters (design K), conf 0.95.")
    w()
    w("| Protocol | lam | Exact 0.90 | Exact 0.95 | Exact 0.975 | Simulated 0.95 | Stage 1 cov. | "
      "Stage 2 cov. | Stage 3 cov. | Width ratio |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for i in range(1, len(PROTOCOLS)):
        for lam in LAMS:
            ex = " | ".join(f4(R[(i, lam, conf)]["cov"]) for conf in CONFS)
            r = R[(i, lam, 0.95)]
            stc = " | ".join(f4(cond(r, st)) for st in (1, 2, 3))
            ratio = r["width"] / K[(i, lam, 0.95)]["width"]
            w(f"| {pname[i]} | {lam} | {ex} | {f4(RS[(i, lam, 0.95)]['cov'])} | {stc} | {ratio:.2f} |")
    w()
    w(f"- Simulated replicates per cell: {N_R}.")
    w()

    w("## 5. Parameter ranges, true parameters at the corners of the ranges")
    w()
    w(f"Design C: exact coverage with the built-in ranges when the truth is a corner of the "
      f"parameter rectangle at level 1 - (1 - conf)/2, lowest over lam in {LAMS_CORNER}.")
    w()
    w("| Protocol | conf | Corner | Lowest exact coverage | at lam | Bound (1 + conf)/2 |")
    w("|---|---:|---|---:|---:|---:|")
    for i in range(1, len(PROTOCOLS)):
        for conf in CONFS:
            for j, corner in enumerate(CORNERS):
                lam = min(LAMS_CORNER, key=lambda x: C[(i, conf, j, x)]["cov"])
                w(f"| {pname[i]} | {CONF_LABEL[conf]} | {corner} | {C[(i, conf, j, lam)]['cov']:.4f} | {lam} | "
                  f"{(1 + conf) / 2:.4f} |")
    w()

    w("## 6. Parameter ranges, true parameters drawn from the bootstrap")
    w()
    w("Design B: analysis with the built-in ranges; every replicate draws its true parameters "
      "from fresh bootstraps of the three profiles (simulated values; stage columns: share / "
      f"coverage at conf 0.95, \"-\" below {N_STAGE_MIN} replicates in the stage).")
    w()
    w("| Protocol | lam | Coverage 0.90 | Coverage 0.95 | Coverage 0.975 | Stage 1 share / coverage | "
      "Stage 2 share / coverage | Stage 3 share / coverage | Mean width 0.95 |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for i in range(1, len(PROTOCOLS)):
        for lam in LAMS:
            cov = " | ".join(f4(B[(i, lam, conf)]["cov"]) for conf in CONFS)
            b = B[(i, lam, 0.95)]
            sts = []
            for st in (1, 2, 3):
                if b["ns"][st] < N_STAGE_MIN:
                    sts.append("-")
                else:
                    sts.append(f"{b['share'][st]:.4f} / {b['covs'][st] / b['share'][st]:.4f}")
            w(f"| {pname[i]} | {lam} | {cov} | {' | '.join(sts)} | {b['width']:.1f} |")
    w()
    w(f"- Replicates per cell: {N_B}; bootstrap of {N_BOOT} refits per profile "
      f"(seed {SEED + 1}); grid, chamber and slide rows drawn independently.")
    w(f"- Replicates with p capped at 1 - 1e-9: {sum(capped.values())} in total ("
      + ", ".join(f"{pname[i]} {capped[i]}" for i in capped) + ").")
    w()

    w("## 7. Sensitivity to p")
    w()
    w("Exact values, known parameters, conf 0.95. Rows: p of the analysis; columns: true p. "
      "Each cell: coverage / relative bias of the point estimate (E[epg] / lam - 1).")
    for name, sp, mx in P_PROTOCOLS:
        for lam in LAMS_P:
            w()
            w(f"{name}, lam {lam} (derived p = {p_true[name][0]:.4f}):")
            w()
            w("| Analysis p | " + " | ".join(f"True p {fmt_p(p)}" for p in P_VALUES) + " |")
            w("|---|" + "---:|" * len(P_VALUES))
            for a, p_a in enumerate(P_VALUES):
                cells = []
                for t in range(len(P_VALUES)):
                    res = P[(name, a, lam, t)]
                    cells.append(f"{res['cov']:.3f} / {res['epg'] / lam - 1:+.2f}")
                w(f"| {fmt_p(p_a)} | {' | '.join(cells)} |")
    w()

    w("## 8. Recorded value (count x factor) against the protocol")
    w()
    w("Design N. v: stored value count x nominal factor of the stage (negative record 0); plain "
      "interval: `estimate_epg(count, factor of the stage, conf)` (negative record: count 0, "
      "factor 7). Biases are relative (E / lam - 1); exact unless stated.")
    w()
    w("Table 8a (conf 0.95):")
    w()
    w("| Protocol | lam | Bias of v, analytic | Bias of v, exact | Bias of v, simulated | "
      "Bias of estimate, exact | Bias of estimate, simulated | Plain interval coverage | "
      "Protocol interval coverage | Plain width | Protocol width |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    worst_plain_z = (0.0, "-")
    for i, (_, sp, mx) in enumerate(PROTOCOLS):
        prot = make_protocol(known(sp, mx))
        for lam in LAMS:
            k, ks, n_, ns_ = K[(i, lam, 0.95)], KS[(i, lam, 0.95)], N[(i, lam, 0.95)], NS[(i, lam, 0.95)]
            w(f"| {pname[i]} | {lam} | {float(recorded_epg_bias(lam, prot)):+.4f} | "
              f"{k['v'] / lam - 1:+.4f} | {ks['v'] / lam - 1:+.4f} | {k['epg'] / lam - 1:+.4f} | "
              f"{ks['epg'] / lam - 1:+.4f} | {n_['cov']:.4f} | {k['cov']:.4f} | "
              f"{n_['width']:.1f} | {k['width']:.1f} |")
            for conf in CONFS:
                e, s = N[(i, lam, conf)], NS[(i, lam, conf)]
                z = abs(s["cov"] - e["cov"]) / se(e["cov"], s["n"])
                if z > worst_plain_z[0]:
                    worst_plain_z = (z, cell(i, lam, conf))
    w()
    w("Table 8b (exact coverage):")
    w()
    w("| Protocol | lam | Plain 0.90 | Protocol 0.90 | Plain 0.975 | Protocol 0.975 |")
    w("|---|---:|---:|---:|---:|---:|")
    for i in range(len(PROTOCOLS)):
        for lam in LAMS:
            w(f"| {pname[i]} | {lam} | {N[(i, lam, 0.90)]['cov']:.4f} | {K[(i, lam, 0.90)]['cov']:.4f} | "
              f"{N[(i, lam, 0.975)]['cov']:.4f} | {K[(i, lam, 0.975)]['cov']:.4f} |")
    w()
    low_plain = min(((i, lam, conf) for i in range(len(PROTOCOLS)) for lam in LAMS for conf in CONFS),
                    key=lambda x: N[x]["cov"] - x[2])
    w(f"- Lowest exact coverage of the plain interval relative to conf: "
      f"{N[low_plain]['cov']:.4f} ({cell(*low_plain)}).")
    w(f"- Simulated against exact coverage of the plain interval: largest abs z "
      f"{worst_plain_z[0]:.2f} ({worst_plain_z[1]}).")
    w()

    w("## 9. Limits for standard records")
    w()
    w("| Protocol | Parameters | Conf | Record | Estimate | Lower | Upper |")
    w("|---|---|---:|---|---:|---:|---:|")
    for i, (_, sp, mx) in enumerate(PROTOCOLS):
        specs = [("known", known(sp, mx))] + ([("ranges", ranged(sp, mx))] if sp is not None else [])
        for label, spec in specs:
            for conf in (0.95, 0.90):
                for s, c in STANDARD:
                    est, lo, hi = TABLE[(spec, conf, s, c)]
                    rec = "negative" if s == 0 else f"({s}, {c})"
                    w(f"| {pname[i]} | {label} | {CONF_LABEL[conf]} | {rec} | {est:.6g} | {lo:.6g} | {hi:.6g} |")
    w()

    w("## 10. Notes")
    w()
    w("- v = count x nominal factor of the stage reached (50, 15, 7), 0 for a negative record. "
      "Stage share: probability of the stage (exact) or fraction of replicates (simulated). "
      "Coverage: probability (exact) or fraction of replicates (simulated) with ci_low <= lam <= "
      "ci_high; conditional coverage of a stage: coverage among the records of that stage.")
    w(f"- Exact: sum over all records with probability >= {EPS:g} (scipy.stats pmfs: stage 1 "
      "G ~ NB(p mC, kC), stage 2 P(C = c) (1 - p)^c, stage 3 P(C = 0) P(S = s), negative "
      "P(C = 0) P(S = 0)), independent of the package; the true value lies in [value, value + "
      f"omitted mass]; largest omitted mass {max_omitted:.3g}. Simulated: Monte Carlo draws.")
    w("- SE(c, n) = sqrt(max(c (1 - c), 1/n) / n); z = (simulated - exact) / SE(exact, n), with "
      "n the replicates of the cell or of the stage.")
    w(f"- lam grids: {LAMS} (designs K, R, B, N); {LAMS_CORNER} (design C); {LAMS_P} "
      "(design P); conf levels 0.90, 0.95, 0.975.")
    w("- Corners at level L = 1 - (1 - conf)/2 of the built-in profiles: K1 all lower ends; K2 "
      "all upper ends; K3 rG low, rC high, k low, rS low (p low); K4 rG high, rC low, kC low, rS "
      "high, kS low (p high); p = min((15/50) rG / rC, 1 - 1e-9).")
    w(f"- Replicates per cell: design K {N_K}, design R {N_R}, design B {N_B}; designs C and P "
      "are exact only; design N uses the cells of design K.")
    w(f"- Bootstrap of design B: `bootstrap_count_model` of each profile with {N_BOOT} refits, "
      f"seed {SEED + 1}.")
    w(f"- Seeds: one generator per simulated cell, `default_rng({SEED} + 100000 x design + "
      "cell)`, design K = 1, R = 2, B = 3, cell = 0-based position in the loop over (protocol, "
      "lam).")
    w(f"- SIM_SCALE {SCALE:g}; the exact columns do not depend on SIM_SCALE.")
    w("- C1, C2: with known parameters, or with ranges and the truth at the point values, an "
      "exact interval must cover at least conf. C3: the interval with ranges spends half of "
      "1 - conf on the parameters, so at a corner of the rectangle it must cover at least "
      "(1 + conf)/2. C4: the simulation and the enumeration must agree within Monte Carlo error. "
      "C5: with parameters drawn from the bootstrap the coverage must not fall below conf by "
      "more than 3 Monte Carlo SE. C6, C7: the interval must be informative conditional on the "
      "stage reached (conf - 0.05 for common stages, 0.60 for rarer ones and with ranges). C8: "
      "the analytic mean of the stored value must equal the enumerated one, and the simulation "
      "must agree with both. C9: with the true p in the analysis the coverage must hold. C10: "
      "every interval contains its estimate. C11: limits increase with the count within a "
      f"stage (strictly for stages 1 and 2 up to count {MONO_STRICT}; above it, and for stage 3, "
      "no decrease beyond a relative 1e-9, since limits of records of negligible probability "
      "agree to 10 or more digits). C12: the lower limit of (2, 9) must be at least a tenth of its estimate.")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"report done after {elapsed()}", flush=True)
    print("written", OUT)
    print(overall)


if __name__ == "__main__":
    main()
