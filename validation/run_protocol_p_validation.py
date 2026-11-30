"""Empirical grounding of p, the share of the chamber's eggs that lie in the
two grids (mcmaster_epg.protocol; default p = 0.3 rG / rC). Writes
validation/PROTOCOL_P_REPORT.md (or the file named by PEST_OUT).

Run from the repository root:  python validation/run_protocol_p_validation.py

p is estimated from every source in the repository: (A) the ratio of the
recoveries of the built-in grid and chamber profiles (the package's derived
p), with a paired parametric bootstrap of the 2013 design, the package's own
range and independent bootstraps; (B) the grid positives among the
chamber-positive fillings of the 2013 data (conditional binomial likelihood,
exact under nesting and same fillings), with a parametric bootstrap that
refits the chamber, and a naive profile-likelihood interval; (B') a marginal
composite likelihood for comparison; and the literature data in
validation/literature/data (Amadesi 2020, Bosco 2018, Grandi 2025). A
mechanical rule gives a recommended p and range per combination; the
bootstrap intervals are calibrated by simulation; and the exact coverage of
the protocol interval is computed when the true p differs from the p of the
analysis.

Parallel layout: pool tasks are chunks of bootstrap replicates, single
bootstrap runs, outer replicates of the calibration check and chunks of
interval records. Every random number comes from
SeedSequence([2030, route, combination, replicate]) (calibration:
[2030, 4, combination, route, outer replicate]) or from a fixed integer seed
of the package's bootstrap functions, so the results do not depend on the
chunking. The pool returns the tasks in order (imap) and the main process
aggregates them in that order, so the report is the same for any number of
processes. Processes: WORKERS, else SLURM_CPUS_PER_TASK, else the CPUs
available here (at most 8), else 2.

Environment variables: SIM_SCALE (default 1) multiplies the numbers of
bootstrap and calibration replicates; WORKERS sets the number of processes;
PEST_OUT names the report file.
"""

from __future__ import annotations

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
from scipy.optimize import brentq, minimize_scalar  # noqa: E402
from scipy.special import gammaln  # noqa: E402
from scipy.stats import beta, chi2, t as student_t  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "literature"))

import protocol_study_common as cm  # noqa: E402
from mcmaster_epg import SequentialProtocol  # noqa: E402
from mcmaster_epg import factors  # noqa: E402
from mcmaster_epg import protocol as P  # noqa: E402
from mcmaster_epg import validation_data as vd  # noqa: E402
from mcmaster_epg.counts import bootstrap_count_model, fitted_counts  # noqa: E402

OUT = cm.report_path(HERE / "PROTOCOL_P_REPORT.md", "PEST_OUT")
SEED = 2030
N_BOOT = cm.scaled(500)      # bootstrap replicates of each 2013 route
N_OUT = cm.scaled(60)        # outer replicates of the calibration check
N_IN = cm.scaled(50)         # inner bootstrap replicates of the calibration check
N_LIT = cm.scaled(500)       # bootstrap replicates of the literature fits
CHUNK = 25                   # bootstrap replicates per pool task
CHUNK_RECORDS = 4            # interval records per pool task
LAMS = (10, 25, 50, 100, 200, 400)
EPS = 1e-12
CONF = 0.95
TAIL = (1 - CONF) / 4
LEVEL = 1 - (1 - CONF) / 2
PGRID = tuple(round(0.15 + 0.05 * i, 2) for i in range(10))
P_BOUNDS = (0.01, 0.99)
P_EDGE = (0.011, 0.989)
WILKS_CUT = float(chi2.ppf(0.95, 1))
LEVELS = np.array(vd.LEVELS, dtype=float)
N_REP = vd.N_REPLICATES
ROUTE_CODE = {"A1": 1, "B": 2, "Bp": 3}
ANALYSES = ("a", "b", "c")
ANALYSIS_TEXT = {"a": "(a) built-in, derived p (32 corners)",
                 "b": "(b) explicit p = recommended p (16 corners)",
                 "c": "(c) explicit p with the ends of the range of all sources (48 corners)"}
AMADESI = ("BE", "IT")
AMADESI_EXPECTED = {"BE": (184, 583), "IT": (186, 574)}
BOSCO = ("hf_he", "hf_se", "sf_he", "sf_se")
# reference values of p, computed from the package constants
P_REF_FACTORS = factors.NOMINAL_COUNTED_ML["two_grids"] / factors.NOMINAL_COUNTED_ML["whole_chamber"]
P_REF_VOLUME = factors.NOMINAL_COUNTED_ML["two_grids"] / factors.CHAMBER_ML
REF_FACTORS_LABEL = (f"nominal factors: {factors.RAYNAUD_FACTORS['whole_chamber']:g}/"
                     f"{factors.RAYNAUD_FACTORS['two_grids']:g}")
REF_VOLUME_LABEL = (f"geometric (volume): two grids {factors.NOMINAL_COUNTED_ML['two_grids']:.2f} ml / "
                    f"chamber {factors.CHAMBER_ML:g} ml")
REF_FACTORS_FORMULA = (f"NOMINAL_COUNTED_ML[\"two_grids\"] / NOMINAL_COUNTED_ML[\"whole_chamber\"] = "
                       f"{factors.NOMINAL_COUNTED_ML['two_grids']:.2f} / "
                       f"{factors.NOMINAL_COUNTED_ML['whole_chamber']:.1f}")
REF_VOLUME_FORMULA = (f"NOMINAL_COUNTED_ML[\"two_grids\"] / CHAMBER_ML = "
                      f"{factors.NOMINAL_COUNTED_ML['two_grids']:.2f} / {factors.CHAMBER_ML:g}")
LIT_VARIANTS = tuple(sorted([f"Amadesi2020_{t}_{v}" for t in AMADESI for v in ("grid", "chamber")]
                            + [f"Bosco2018_{t}_{v}" for t in BOSCO for v in ("grid", "chamber")]))


# ---------------------------------------------------------------- model pieces
def combo_fits(i):
    _, sp, mx = cm.COMBOS[i]
    return fitted_counts(sp, mx, "whole_chamber"), fitted_counts(sp, mx, "two_grids")


def combo_positives(i):
    _, sp, mx = cm.COMBOS[i]
    return (np.array(vd.positives((sp, mx, "two_grids")), dtype=float),
            np.array(vd.positives((sp, mx, "whole_chamber")), dtype=float))


def pos_prob(m, k):
    """P(count > 0) of NB(mean m, dispersion k); 1 - exp(-m) for k = inf."""
    m = np.asarray(m, dtype=float)
    if math.isinf(k):
        return -np.expm1(-m)
    return -np.expm1(-k * np.log1p(m / k))


def ell_b(p, r_c, k_c, x_g, x_c):
    """Conditional log-likelihood of route B: grid positives among the
    chamber-positive fillings, success probability piG / piC."""
    m_c = r_c * LEVELS / cm.F2
    q = pos_prob(p * m_c, k_c) / pos_prob(m_c, k_c)
    return float(np.sum(x_g * np.log(q) + (x_c - x_g) * np.log1p(-q)))


def ell_bp(p, r_c, k_c, x_g):
    """Marginal composite log-likelihood of route B': Binomial(xG; 20, piG)."""
    pi_g = pos_prob(p * r_c * LEVELS / cm.F2, k_c)
    n = float(N_REP)
    const = gammaln(n + 1) - gammaln(x_g + 1) - gammaln(n - x_g + 1)
    return float(np.sum(const + x_g * np.log(pi_g) + (n - x_g) * np.log1p(-pi_g)))


def argmax(fun):
    """(argmax, maximum) of fun on P_BOUNDS (bounded Brent, xatol 1e-8)."""
    res = minimize_scalar(lambda p: -fun(p), bounds=P_BOUNDS, method="bounded",
                          options={"xatol": 1e-8})
    return float(res.x), -float(res.fun)


def p_route_b(r_c, k_c, x_g, x_c):
    return argmax(lambda p: ell_b(p, r_c, k_c, x_g, x_c))[0]


def p_route_bp(r_c, k_c, x_g):
    return argmax(lambda p: ell_bp(p, r_c, k_c, x_g))[0]


def sim_pair(rng, r_c, k_c, p):
    """Paired validation study (arm same, no slide): chamber counts for all
    levels, then the grids as binomial thinning of the same fillings."""
    chamber = np.array([cm.draw_nb(rng, r_c * lev / cm.F2, k_c, N_REP) for lev in vd.LEVELS])
    grids = np.array([rng.binomial(chamber[i], p) for i in range(len(vd.LEVELS))])
    return grids, chamber


def wilks_b(r_c, k_c, x_g, x_c, p_hat):
    """Naive profile-likelihood interval of route B with the chamber fixed:
    2 (ell(pB) - ell(p)) = chi2(0.95, 1); a missing crossing gives the end of
    (1e-6, 1 - 1e-6)."""
    top = ell_b(p_hat, r_c, k_c, x_g, x_c)

    def g(p):
        return 2 * (top - ell_b(p, r_c, k_c, x_g, x_c)) - WILKS_CUT
    lo_end, hi_end = 1e-6, 1 - 1e-6
    lo = brentq(g, lo_end, p_hat, xtol=1e-12) if g(lo_end) > 0 else lo_end
    hi = brentq(g, p_hat, hi_end, xtol=1e-12) if g(hi_end) > 0 else hi_end
    return lo, hi


# ---------------------------------------------------------------- pool tasks
def boot_chunk(route, i, first, last, p_truth):
    """Replicates first..last-1 of a 2013 bootstrap route (A1, B, Bp) of
    combination i with true p `p_truth`."""
    fc, fg = combo_fits(i)
    out = []
    for b in range(first, last):
        rng = np.random.default_rng(np.random.SeedSequence([SEED, ROUTE_CODE[route], i, b]))
        grids, chamber = sim_pair(rng, fc.recovery, fc.k, p_truth)
        fcb = cm.fit_variant(chamber, cm.F2, start=cm.fit_start(fc))
        if route == "A1":
            fgb = cm.fit_variant(grids, cm.F1, start=cm.fit_start(fg))
            out.append((cm.F2 / cm.F1) * fgb.recovery / fcb.recovery)
        elif route == "B":
            out.append(p_route_b(fcb.recovery, fcb.k, (grids > 0).sum(axis=1).astype(float),
                                 (chamber > 0).sum(axis=1).astype(float)))
        else:
            out.append(p_route_bp(fcb.recovery, fcb.k, (grids > 0).sum(axis=1).astype(float)))
    return np.array(out)


def a3_task(i, variant):
    """Independent bootstrap of a built-in fit as in the package (seed SEED + 1
    + i for the grids, SEED + 11 + i for the chamber)."""
    fc, fg = combo_fits(i)
    fit, seed = (fg, SEED + 1 + i) if variant == "two_grids" else (fc, SEED + 11 + i)
    return bootstrap_count_model(fit, vd.LEVELS, N_REP, n_boot=N_BOOT, seed=seed)


def literature_task(j):
    """Fit and bootstrap of one literature data set (seed SEED + 100 + j)."""
    import fit_summary as fs
    import run_literature_validation as rl
    vid = LIT_VARIANTS[j]
    _, d = rl.designs()[vid]
    f = fs.fit(d)
    fs.bootstrap(d, f, n_boot=N_LIT, seed=SEED + 100 + j)
    return float(f.recovery), np.array(f.boot["recovery"], dtype=float)


def calibration_task(i, route, index):
    """One outer study of the calibration check: truth (rC, kC, pA), estimate
    and N_IN-replicate bootstrap interval of route A (route 0) or B (route 1)."""
    fc, fg = combo_fits(i)
    p0 = (cm.F2 / cm.F1) * fg.recovery / fc.recovery
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 4, i, route, index]))
    grids, chamber = sim_pair(rng, fc.recovery, fc.k, p0)
    fco = cm.fit_variant(chamber, cm.F2)
    boots = []
    if route == 0:
        fgo = cm.fit_variant(grids, cm.F1)
        p_hat = (cm.F2 / cm.F1) * fgo.recovery / fco.recovery
        for _ in range(N_IN):
            g2, c2 = sim_pair(rng, fco.recovery, fco.k, p_hat)
            fc2 = cm.fit_variant(c2, cm.F2, start=cm.fit_start(fco))
            fg2 = cm.fit_variant(g2, cm.F1, start=cm.fit_start(fgo))
            boots.append((cm.F2 / cm.F1) * fg2.recovery / fc2.recovery)
    else:
        p_hat = p_route_b(fco.recovery, fco.k, (grids > 0).sum(axis=1).astype(float),
                          (chamber > 0).sum(axis=1).astype(float))
        for _ in range(N_IN):
            g2, c2 = sim_pair(rng, fco.recovery, fco.k, p_hat)
            fc2 = cm.fit_variant(c2, cm.F2, start=cm.fit_start(fco))
            boots.append(p_route_b(fc2.recovery, fc2.k, (g2 > 0).sum(axis=1).astype(float),
                                   (c2 > 0).sum(axis=1).astype(float)))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(p_hat), float(lo), float(hi), bool(np.all(np.isfinite(boots)))


def analysis_setup(i, p_rec, lo_all, hi_all):
    """(thetas, point theta, factors) of the analyses (a), (b), (c)."""
    _, sp, mx = cm.COMBOS[i]
    builtin = cm.builtin_protocol(sp, mx)
    prot_b = SequentialProtocol(list(builtin.profiles), p=p_rec)
    corners_b = P._corner_thetas(prot_b, LEVEL)
    corners_c = [(r_c, k_c, r_s, k_s, p_end) for r_c, k_c, r_s, k_s, _ in corners_b
                 for p_end in (p_rec, lo_all, hi_all)]
    return {"a": (P._corner_thetas(builtin, LEVEL), P._point_theta(builtin), builtin.factors),
            "b": (corners_b, P._point_theta(prot_b), prot_b.factors),
            "c": (corners_c, P._point_theta(prot_b), prot_b.factors)}


def interval_task(i, analysis, p_rec, lo_all, hi_all, records):
    thetas, point, factors = analysis_setup(i, p_rec, lo_all, hi_all)[analysis]
    return [cm.interval_E_thetas(thetas, point, factors, s, c, TAIL) for s, c in records]


def run_task(task):
    kind = task[0]
    if kind == "boot":
        return boot_chunk(*task[1:])
    if kind == "a3":
        return a3_task(*task[1:])
    if kind == "lit":
        return literature_task(task[1])
    if kind == "cal":
        return calibration_task(*task[1:])
    return interval_task(*task[1:])


# ---------------------------------------------------------------- main
def main():
    start = time.perf_counter()

    def elapsed():
        return time.perf_counter() - start

    n_proc = cm.processes()
    names = [c[0] for c in cm.COMBOS]
    n_combo = len(cm.COMBOS)
    print(f"SIM_SCALE {cm.SCALE:g}: N_BOOT {N_BOOT}, N_OUT {N_OUT}, N_IN {N_IN}, N_LIT {N_LIT}; "
          f"{n_proc} processes", flush=True)

    # ------------------------------------------------------------ point estimates (main)
    est = {}
    for i, (_, sp, mx) in enumerate(cm.COMBOS):
        fc, fg = combo_fits(i)
        x_g, x_c = combo_positives(i)
        prot = cm.builtin_protocol(sp, mx)
        p_a = (cm.F2 / cm.F1) * fg.recovery / fc.recovery
        p_b, ell_top = argmax(lambda p: ell_b(p, fc.recovery, fc.k, x_g, x_c))
        p_bp, ellp_top = argmax(lambda p: ell_bp(p, fc.recovery, fc.k, x_g))
        est[i] = {"fc": fc, "fg": fg, "x_g": x_g, "x_c": x_c, "pA": p_a, "pB": p_b, "pBp": p_bp,
                  "ell": ell_top, "ellp": ellp_top, "pkg_p": prot.p,
                  "pkg_range": prot.p_range(0.95),
                  "wilks": wilks_b(fc.recovery, fc.k, x_g, x_c, p_b)}

    # ------------------------------------------------------------ phase 1 tasks
    tasks = [("a3", i, v) for i in range(n_combo) for v in ("two_grids", "whole_chamber")]
    tasks += [("lit", j) for j in range(len(LIT_VARIANTS))]
    tasks += [("cal", i, r, j) for i in range(n_combo) for r in (0, 1) for j in range(N_OUT)]
    for route, key in (("A1", "pA"), ("B", "pB"), ("Bp", "pBp")):
        for i in range(n_combo):
            for first in range(0, N_BOOT, CHUNK):
                tasks.append(("boot", route, i, first, min(first + CHUNK, N_BOOT), est[i][key]))
    print(f"phase 1: {len(tasks)} tasks after {elapsed():.0f} s", flush=True)
    with Pool(n_proc) as pool:
        res1 = list(pool.imap(run_task, tasks, chunksize=1))
        print(f"phase 1 done after {elapsed():.0f} s", flush=True)
        a3, lit, cal, boot = {}, {}, {}, {}
        for task, r in zip(tasks, res1):
            if task[0] == "a3":
                a3[(task[1], task[2])] = r
            elif task[0] == "lit":
                lit[LIT_VARIANTS[task[1]]] = r
            elif task[0] == "cal":
                cal.setdefault((task[1], task[2]), []).append(r)
            else:
                boot.setdefault((task[1], task[2]), []).append(r)
        boot = {k: np.concatenate(v) for k, v in boot.items()}

        # -------------------------------------------------------- intervals A1, A3, B, B'
        for i in range(n_combo):
            e = est[i]
            e["A1"] = tuple(np.percentile(boot[("A1", i)], [2.5, 97.5]))
            rg = a3[(i, "two_grids")][:, 0]
            rc = a3[(i, "whole_chamber")][:, 0]
            e["A3"] = tuple(np.percentile((cm.F2 / cm.F1) * rg / rc, [2.5, 97.5]))
            e["B_boot"] = tuple(np.percentile(boot[("B", i)], [2.5, 97.5]))
            e["Bp_boot"] = tuple(np.percentile(boot[("Bp", i)], [2.5, 97.5]))

        # -------------------------------------------------------- literature routes
        designs = __import__("run_literature_validation").designs()
        lit_rows = []          # (source, pair, route, p, lo, hi, note, gives_p)
        for tag in AMADESI:
            gid, cid = f"Amadesi2020_{tag}_grid", f"Amadesi2020_{tag}_chamber"
            dg, dc = designs[gid][1], designs[cid][1]
            gt = np.round(dg.mean * dg.n).astype(int)
            ct = np.round(dc.mean * dc.n).astype(int)
            a, b = int(gt.sum()), int(ct.sum())
            p_pool = a / b
            cp_lo = float(beta.ppf(0.025, a, b - a + 1)) if a > 0 else 0.0
            cp_hi = float(beta.ppf(0.975, a + 1, b - a)) if a < b else 1.0
            n_lev = len(gt)
            loo = np.array([(a - gt[j]) / (b - ct[j]) for j in range(n_lev)])
            half = float(student_t.ppf(0.975, n_lev - 1)) * math.sqrt(
                (n_lev - 1) / n_lev * float(np.sum((loo - loo.mean()) ** 2)))
            lit_rows.append(("Amadesi 2020", tag, "direct pooled share, Clopper-Pearson", p_pool, cp_lo,
                             cp_hi, f"{a}/{b} eggs, grids and chamber on the same fillings (inferred)",
                             True, ("amadesi", tag, a, b)))
            lit_rows.append(("Amadesi 2020", tag, "direct pooled share, leave-one-level-out jackknife",
                             p_pool, p_pool - half, p_pool + half,
                             f"{n_lev} levels as clusters, t({n_lev - 1})", True, None))
            rg_hat, rg_b = lit[gid]
            rc_hat, rc_b = lit[cid]
            ratio = (cm.F2 / cm.F1) * rg_b / rc_b
            lo, hi = np.percentile(ratio, [2.5, 97.5])
            lit_rows.append(("Amadesi 2020", tag, "recovery ratio 0.3 r_grid / r_chamber",
                             (cm.F2 / cm.F1) * rg_hat / rc_hat, float(lo), float(hi),
                             f"independent bootstraps ({N_LIT}), means only (Poisson)", True, None))
        for tag in BOSCO:
            gid, cid = f"Bosco2018_{tag}_grid", f"Bosco2018_{tag}_chamber"
            rg_hat, rg_b = lit[gid]
            rc_hat, rc_b = lit[cid]
            ratio = (cm.F2 / cm.F1) * rg_b / rc_b
            lo, hi = np.percentile(ratio, [2.5, 97.5])
            lit_rows.append(("Bosco 2018", tag, "recovery ratio 0.3 r_grid / r_chamber",
                             (cm.F2 / cm.F1) * rg_hat / rc_hat, float(lo), float(hi),
                             f"independent bootstraps ({N_LIT}); grids and chamber on separate sets",
                             True, None))
        lit_rows.append(("Grandi 2025", "B_mm", "none", None, None, None,
                         "grids only, no chamber reading: no information on p", False, None))
        lit_rows.append(("Reference", REF_FACTORS_LABEL, "package constants", P_REF_FACTORS, None, None,
                         f"{REF_FACTORS_FORMULA} (= whole-chamber factor / two-grid factor; the factor "
                         f"{factors.RAYNAUD_FACTORS['whole_chamber']:g} implies "
                         f"{factors.NOMINAL_COUNTED_ML['whole_chamber']:.1f} ml counted)", False, None))
        lit_rows.append(("Reference", REF_VOLUME_LABEL, "package constants", P_REF_VOLUME, None, None,
                         f"{REF_VOLUME_FORMULA} (eggs spread evenly over the chamber); reported for "
                         "comparison", False, None))
        lit_points = [r[3] for r in lit_rows if r[7]]
        lit_min, lit_max = min(lit_points), max(lit_points)

        # -------------------------------------------------------- recommendation rule
        for i in range(n_combo):
            e = est[i]
            a_lo, a_hi = e["A1"]
            b_lo, b_hi = e["B_boot"]
            if b_lo <= e["pA"] <= b_hi:
                e["p_rec"], e["flag"] = e["pA"], "-"
            else:
                e["p_rec"], e["flag"] = (e["pA"] + e["pB"]) / 2, "routes disagree"
            e["range_2013"] = (min(a_lo, b_lo), max(a_hi, b_hi))
            e["range_all"] = (min(e["range_2013"][0], lit_min), max(e["range_2013"][1], lit_max))

        # -------------------------------------------------------- phase 2: coverage, p uncertain
        ptrue = {}
        records = {}
        for i in range(n_combo):
            e = est[i]
            pts = {float(p) for p in PGRID} | {e["p_rec"], e["pA"], e["pB"], *e["range_all"]}
            ptrue[i] = sorted(pts)
            r_c, k_c, r_s, k_s, _ = cm.point_theta(*cm.COMBOS[i][1:])
            recs = set(cm.STANDARD)
            for p in ptrue[i]:
                recs |= cm.record_set((r_c, k_c, r_s, k_s, p), LAMS, EPS)
            records[i] = sorted(recs)
        tasks2 = []
        for i in range(n_combo):
            e = est[i]
            for an in ("c", "a", "b"):
                recs = records[i]
                for j in range(0, len(recs), CHUNK_RECORDS):
                    tasks2.append(("int", i, an, e["p_rec"], e["range_all"][0], e["range_all"][1],
                                   recs[j:j + CHUNK_RECORDS]))
        print(f"phase 2: {len(tasks2)} interval tasks "
              f"({sum(len(r) for r in records.values())} records x 3 analyses) after {elapsed():.0f} s",
              flush=True)
        res2 = list(pool.imap(run_task, tasks2, chunksize=1))
    print(f"phase 2 done after {elapsed():.0f} s", flush=True)
    tables = {}
    for task, part in zip(tasks2, res2):
        tab = tables.setdefault((task[1], task[2]), {})
        for rec, row in zip(task[6], part):
            tab[rec] = row

    cov = {}       # (i, analysis) -> (n_p, n_lam) marginal coverage
    covom = {}     # coverage + omitted mass
    wid = {}
    cond_low = {}
    max_omitted = 0.0
    for i in range(n_combo):
        r_c, k_c, r_s, k_s, _ = cm.point_theta(*cm.COMBOS[i][1:])
        for an in ANALYSES:
            c = np.zeros((len(ptrue[i]), len(LAMS)))
            co = np.zeros_like(c)
            wd = np.zeros_like(c)
            low = None
            for pi, p in enumerate(ptrue[i]):
                theta = (r_c, k_c, r_s, k_s, p)
                for li, lam in enumerate(LAMS):
                    share, cv, wv, om = cm.exact_cell(theta, lam, tables[(i, an)], EPS)
                    c[pi, li], co[pi, li], wd[pi, li] = cv.sum(), cv.sum() + om, wv.sum()
                    max_omitted = max(max_omitted, om)
                    for st in range(4):
                        if share[st] >= 0.20:
                            v = cv[st] / share[st]
                            if low is None or v < low[0]:
                                low = (v, f"p_true {p:.4f}, lam {lam}, {cm.stage_label(st)}")
            cov[(i, an)], covom[(i, an)], wid[(i, an)] = c, co, wd
            cond_low[(i, an)] = low

    def interp_cov(i, an, sample):
        """(n_lam, n_sample) coverage at the sampled true p (piecewise linear)."""
        x = np.array(ptrue[i])
        return np.array([np.interp(sample, x, cov[(i, an)][:, li]) for li in range(len(LAMS))])

    summary = {}
    for i in range(n_combo):
        e = est[i]
        lo_all, hi_all = e["range_all"]
        inside = [pi for pi, p in enumerate(ptrue[i])
                  if (p in PGRID and lo_all <= p <= hi_all) or p in (lo_all, hi_all)]
        prec = ptrue[i].index(e["p_rec"])
        for an in ANALYSES:
            row = {}
            for route, key in (("A", "A1"), ("B", "B")):
                vals = interp_cov(i, an, boot[(key, i)])
                means = vals.mean(axis=1)
                p5 = np.percentile(vals, 5, axis=1)
                lm, l5 = int(np.argmin(means)), int(np.argmin(p5))
                row[route] = (float(means[lm]), LAMS[lm], float(p5[l5]), LAMS[l5])
            worst = cov[(i, an)][inside].min(axis=0)
            lw = int(np.argmin(worst))
            row["worst"] = (float(worst[lw]), LAMS[lw])
            ratios = wid[(i, "c")][prec] / wid[(i, "b")][prec]
            row["ratio"] = float(np.mean(ratios))
            summary[(i, an)] = row

    # ------------------------------------------------------------ criteria
    crit = {
        "P1": cm.Criterion("P1", "Route A point estimate equals the package derived p, relative "
                           "difference <= 1e-12"),
        "P2": cm.Criterion("P2", "Nesting xG <= xC at all (combination, level) pairs", "count"),
        "P3": cm.Criterion("P3", "Route B and B' estimates inside (0.011, 0.989) with a finite "
                           "objective", "count"),
        "P4": cm.Criterion("P4", "Amadesi pooled shares equal 184/583 and 186/574, abs difference "
                           "<= 5e-4"),
        "P5": cm.Criterion("P5", "Bootstrap draws finite; share of route-B bootstrap estimates at the "
                           "bounds (<= 0.011 or >= 0.989) <= 0.01"),
        "P6": cm.Criterion("P6", "Analysis (a) at p_true = derived p: exact coverage + omitted mass "
                           ">= 0.95 - 1e-9, every lam and combination"),
        "P7": cm.Criterion("P7", "At p_true = recommended p: coverage of (c) >= coverage of (b) - "
                           "1e-9, every lam and combination"),
        "P8": cm.Criterion("P8", "Every table value finite", "count"),
    }
    for i in range(n_combo):
        e = est[i]
        crit["P1"].margin(1e-12 - abs(e["pA"] - e["pkg_p"]) / e["pkg_p"], names[i])
        for j, lev in enumerate(vd.LEVELS):
            crit["P2"].count(e["x_g"][j] > e["x_c"][j], f"{names[i]}, level {lev}")
        for label, p, val in (("B", e["pB"], e["ell"]), ("B'", e["pBp"], e["ellp"])):
            crit["P3"].count(not (P_EDGE[0] < p < P_EDGE[1] and math.isfinite(val)),
                             f"{names[i]}, route {label}")
        b = boot[("B", i)]
        finite = all(np.all(np.isfinite(boot[(k, i)])) for k in ("A1", "B", "Bp")) and \
            np.all(np.isfinite(a3[(i, "two_grids")][:, 0])) and \
            np.all(np.isfinite(a3[(i, "whole_chamber")][:, 0])) and \
            all(r[3] for r in cal[(i, 0)] + cal[(i, 1)])
        at_bounds = float(np.mean((b <= P_EDGE[0]) | (b >= P_EDGE[1])))
        crit["P5"].margin((0.01 - at_bounds) if finite else -1.0, names[i])
        a_idx = ptrue[i].index(e["pA"])
        prec = ptrue[i].index(e["p_rec"])
        for li, lam in enumerate(LAMS):
            crit["P6"].margin(covom[(i, "a")][a_idx, li] - (0.95 - 1e-9), f"{names[i]}, lam {lam}")
            crit["P7"].margin(cov[(i, "c")][prec, li] - cov[(i, "b")][prec, li] + 1e-9,
                              f"{names[i]}, lam {lam}")
    lit_finite = all(np.all(np.isfinite(v[1])) for v in lit.values())
    for row in lit_rows:
        if row[8] is not None:
            _, tag, a, b = row[8]
            exp_a, exp_b = AMADESI_EXPECTED[tag]
            crit["P4"].margin(5e-4 - abs(a / b - exp_a / exp_b), f"Amadesi 2020 {tag}")
    if not lit_finite:
        crit["P5"].margin(-1.0, "literature bootstrap")

    # ------------------------------------------------------------ report body
    num = cm.Numbers()
    body = []

    def w(text=""):
        body.append(text)

    def iv(lo, hi, d=4):
        return f"{num.fix(lo, d)} to {num.fix(hi, d)}"

    w("## 1. Estimates of p from the 2013 data")
    w()
    w(f"Routes: A, recovery ratio p = 0.3 rG / rC of the built-in fits (the package's derived p); "
      f"B, conditional likelihood of the grid positives among the chamber-positive fillings (chamber "
      f"at its built-in fit); B', marginal composite likelihood (comparison only). Bootstrap: "
      f"{N_BOOT} replicates, 95% percentile intervals.")
    for i in range(n_combo):
        e = est[i]
        w()
        w(f"### {names[i]}")
        w()
        w("| Route | Estimate | 95% interval | Method |")
        w("|---|---:|---|---|")
        w(f"| A1 (recovery ratio, paired bootstrap) | {num.fix(e['pA'])} | {iv(*e['A1'])} | "
          "paired parametric bootstrap of the 2013 design (C ~ NB, G | C ~ Bin(C, pA)), refits of "
          "chamber and grids on rounded ln-moments |")
        w(f"| A2 (recovery ratio, package range) | {num.fix(e['pA'])} | {iv(*e['pkg_range'])} | "
          "`SequentialProtocol.p_range(0.95)`: extremes of the stored 2.5 and 97.5 percentiles of rG "
          "and rC |")
        w(f"| A3 (recovery ratio, independent bootstraps) | {num.fix(e['pA'])} | {iv(*e['A3'])} | "
          "independent `bootstrap_count_model` runs of the grid and chamber fits |")
        w(f"| B (conditional, bootstrap) | {num.fix(e['pB'])} | {iv(*e['B_boot'])} | parametric "
          "bootstrap from the nested model at pB, chamber refitted in every replicate |")
        w(f"| B (conditional, naive profile) | {num.fix(e['pB'])} | {iv(*e['wilks'])} | "
          "2 (ell(pB) - ell(p)) = 3.841 with the chamber fit held fixed |")
        w(f"| B' (marginal composite, bootstrap) | {num.fix(e['pBp'])} | {iv(*e['Bp_boot'])} | "
          "Binomial(xG; 20, piG), grid and chamber readings treated as independent |")
        w()
        w("| Level | Positive grids | Positive chamber | Predicted grids (route B) | Predicted chamber |")
        w("|---:|---:|---:|---:|---:|")
        m_c = e["fc"].recovery * LEVELS / cm.F2
        pred_g = N_REP * pos_prob(e["pB"] * m_c, e["fc"].k)
        pred_c = N_REP * pos_prob(m_c, e["fc"].k)
        for j, lev in enumerate(vd.LEVELS):
            w(f"| {lev} | {int(e['x_g'][j])} | {int(e['x_c'][j])} | {num.fix(pred_g[j], 1)} | "
              f"{num.fix(pred_c[j], 1)} |")
    w()

    w("## 2. Estimates of p from the literature data")
    w()
    w("Data: `validation/literature/data/` (studies.csv, levels.csv). Direct share: eggs in the grids "
      "/ eggs in the chamber, totals = mean count x n per level rounded to whole eggs. Recovery ratio: "
      "count model fitted by `fit_summary` to each reading, percentile interval of independent "
      f"parametric bootstraps ({N_LIT} replicates each).")
    w()
    w("| Source | Pair | Route | p | 95% interval | Note |")
    w("|---|---|---|---:|---|---|")
    for src, pair, route, p, lo, hi, note, _, _ in lit_rows:
        pv = "-" if p is None else num.fix(p)
        ivt = "-" if lo is None else iv(lo, hi)
        w(f"| {src} | {pair} | {route} | {pv} | {ivt} | {note} |")
    w()
    w(f"- Smallest and largest literature point estimate that gives a p: {num.fix(lit_min)} and "
      f"{num.fix(lit_max)}.")
    w()

    w("## 3. Recommended p and range per combination")
    w()
    w("Rule: p_rec = pA when pA lies in the bootstrap interval of route B, else (pA + pB) / 2 with the "
      "flag \"routes disagree\"; range 2013 = [min(A1 lower, B lower), max(A1 upper, B upper)]; range "
      "of all sources: range 2013 widened to the smallest and largest literature point estimate.")
    w()
    w("| Combination | Derived p (A) | p (B) | Recommended p | Range 2013 | Range all sources | Flag | Package p range (0.95) |")
    w("|---|---:|---:|---:|---|---|---|---|")
    for i in range(n_combo):
        e = est[i]
        w(f"| {names[i]} | {num.fix(e['pA'])} | {num.fix(e['pB'])} | {num.fix(e['p_rec'])} | "
          f"{iv(*e['range_2013'])} | {iv(*e['range_all'])} | {e['flag']} | {iv(*e['pkg_range'])} |")
    w()
    for i in range(n_combo):
        e = est[i]
        agree = ("route B agrees with the derived p" if e["flag"] == "-" else
                 "the derived p lies outside the route-B interval, so the midpoint of the two routes is "
                 "recommended")
        w(f"- {names[i]}: {agree}; recommended p {num.fix(e['p_rec'])} (references: "
          f"{REF_FACTORS_LABEL} {P_REF_FACTORS:.4f}; {REF_VOLUME_LABEL} {P_REF_VOLUME:.4f}), range "
          f"{iv(*e['range_2013'])} from the 2013 data and "
          f"{iv(*e['range_all'])} with the literature.")
    w()

    w("## 4. Calibration of the bootstrap intervals")
    w()
    w(f"{N_OUT} outer studies per combination and route from the truth (rC, kC) = built-in chamber "
      f"fit and p0 = pA (paired design); each gets its estimate and a bootstrap interval with {N_IN} "
      "inner replicates. Flag: coverage below 0.90.")
    w()
    w("| Combination | Route | Coverage of the 95% interval | Mean estimate - truth | SD of estimate | Mean interval length | Flag |")
    w("|---|---|---:|---:|---:|---:|---|")
    cal_low = []
    for i in range(n_combo):
        p0 = est[i]["pA"]
        for r, label in ((0, "A"), (1, "B")):
            rows = cal[(i, r)]
            ph = np.array([x[0] for x in rows])
            cover = float(np.mean([x[1] <= p0 <= x[2] for x in rows]))
            length = float(np.mean([x[2] - x[1] for x in rows]))
            sd = float(ph.std(ddof=1)) if ph.size > 1 else 0.0
            flag = "coverage below 0.90" if cover < 0.90 else "-"
            if cover < 0.90:
                cal_low.append((f"{names[i]}, route {label}", cover))
            w(f"| {names[i]} | {label} | {num.fix(cover)} | {num.signed(ph.mean() - p0)} | "
              f"{num.fix(sd)} | {num.fix(length)} | {flag} |")
    w()
    w(f"- Outer replicates {N_OUT}, inner replicates {N_IN} per combination and route.")
    w()

    w("## 5. Coverage of the protocol when p is uncertain")
    w()
    w(f"Exact coverage (records with probability >= {EPS:g}) of the protocol interval at conf 0.95 "
      "(tail 0.0125, rectangle level 0.975, built-in profile ranges), truth at the built-in point values "
      "of (rC, kC, rS, kS) and p_true. Analyses: " + "; ".join(ANALYSIS_TEXT[a] for a in ANALYSES) + ".")
    low_avg, low_worst = [], []
    for i in range(n_combo):
        e = est[i]
        special = {e["pA"]: "derived", e["pB"]: "route B", e["p_rec"]: "recommended",
                   e["range_all"][0]: "range low", e["range_all"][1]: "range high"}
        for an in ANALYSES:
            w()
            w(f"### {names[i]}, analysis {ANALYSIS_TEXT[an]}")
            w()
            w("| p_true | lam 10 | lam 25 | lam 50 | lam 100 | lam 200 | lam 400 | Lowest |")
            w("|---|---:|---:|---:|---:|---:|---:|---:|")
            for pi, p in enumerate(ptrue[i]):
                tag = f" ({special[p]})" if p in special else ""
                vals = cov[(i, an)][pi]
                w(f"| {p:.4f}{tag} | " + " | ".join(num.fix(v) for v in vals) +
                  f" | {num.fix(vals.min())} |")
    w()
    w("Summary (lowest over lam, with the lam): average coverage when the true p is drawn from the "
      "bootstrap sample of route A (A1) or B, its 5th percentile, and the worst case over the "
      "recommended range of all sources (grid points inside it and its ends).")
    w()
    w("| Combination | Analysis | Average coverage, truth from route A | 5th percentile | Average, truth from route B | 5th percentile | Worst case over the recommended range | Width ratio (c)/(b) |")
    w("|---|---|---:|---:|---:|---:|---:|---:|")
    for i in range(n_combo):
        for an in ANALYSES:
            s = summary[(i, an)]
            ra, rb, wc = s["A"], s["B"], s["worst"]
            w(f"| {names[i]} | ({an}) | {num.fix(ra[0])} (lam {ra[1]}) | {num.fix(ra[2])} (lam {ra[3]}) | "
              f"{num.fix(rb[0])} (lam {rb[1]}) | {num.fix(rb[2])} (lam {rb[3]}) | "
              f"{num.fix(wc[0])} (lam {wc[1]}) | {num.fix(s['ratio'], 2)} |")
            for route, val, lam in (("A", ra[0], ra[1]), ("B", rb[0], rb[1])):
                if val < 0.95 - 0.01:
                    low_avg.append((f"{names[i]}, analysis ({an}), truth from route {route}, lam {lam}",
                                    val))
            if wc[0] < 0.95:
                low_worst.append((f"{names[i]}, analysis ({an}), lam {wc[1]}", wc[0]))
    w()
    w("Mean width at p_true = recommended p:")
    w()
    w("| Combination | lam | Width (a) | Width (b) | Width (c) | Ratio (c)/(b) |")
    w("|---|---:|---:|---:|---:|---:|")
    for i in range(n_combo):
        prec = ptrue[i].index(est[i]["p_rec"])
        for li, lam in enumerate(LAMS):
            wa, wb, wcv = (wid[(i, an)][prec, li] for an in ANALYSES)
            w(f"| {names[i]} | {lam} | {num.fix(wa, 1)} | {num.fix(wb, 1)} | {num.fix(wcv, 1)} | "
              f"{num.fix(wcv / wb, 2)} |")
    w()
    for i in range(n_combo):
        for an in ANALYSES:
            low = cond_low[(i, an)]
            if low is not None:
                w(f"- Lowest conditional coverage (stage share >= 0.20), {names[i]}, analysis ({an}): "
                  f"{num.fix(low[0])} ({low[1]}).")
    w()

    w("## 6. Notes")
    w()
    w("- Nesting and pairing: in 2013 the grids were read on the same fillings as the whole chamber, so "
      "a positive grid reading implies a positive chamber reading (xG <= xC, check P2) and, given C, the "
      "grid count is Bin(C, p). Under this model the probability that the grids are positive given a "
      "positive chamber is piG / piC, with piC = 1 - (1 + mC / kC)^(-kC) and piG the same at p mC; the "
      "conditional likelihood of route B is binomial in these probabilities and needs only the "
      "positives per level and the chamber fit.")
    w(f"- Bootstrap: parametric, {N_BOOT} replicates per route; every replicate simulates the paired "
      "2013 design (8 levels x 20, chamber NB, grids binomial thinning) and refits with the package "
      "code (`fit_count_model` on ln-moments rounded to two decimals, started at the fit that generated "
      "the replicate, as `bootstrap_count_model` does); route B also refits the chamber, so its interval "
      "includes the uncertainty of (rC, kC). 95% percentile intervals.")
    w("- Jackknife: leave-one-level-out over the 5 levels of Amadesi 2020 (levels as clusters, which "
      "allows heterogeneity between levels), p_pooled +/- t(0.975, 4) sqrt(4/5 sum (p_(-i) - mean)^2).")
    w(f"- Exact coverage: all records with probability >= {EPS:g} at the truth enumerated with scipy.stats; "
      f"the true value lies in [value, value + omitted mass]; largest omitted mass {max_omitted:.3g}.")
    w("- Average coverage under the sampling distribution of p: the bootstrap sample of a route, centred "
      "at its estimate, stands in for the distribution of the true p given the estimate; the coverage is "
      "interpolated linearly between the p_true points (constant beyond the ends).")
    w("- Limits: the pairing assumes the grids and the chamber were read on the same fillings (stated for "
      "2013, inferred for Amadesi 2020); the truth of the coverage study keeps (rC, kC, rS, kS) at their "
      "built-in point values; the literature data come from other egg types and laboratories.")
    # every estimate of p and every interval end shown in sections 1 to 3 (references excluded)
    shown = []
    for e in est.values():
        shown += [e["pA"], e["pB"], e["pBp"], e["p_rec"], *e["A1"], *e["pkg_range"], *e["A3"],
                  *e["B_boot"], *e["wilks"], *e["Bp_boot"], *e["range_2013"], *e["range_all"]]
    for row in lit_rows:
        if row[7]:
            shown += [row[3], row[4], row[5]]
    above = min(shown) > P_REF_VOLUME
    w(f"- Reference values of p, computed from the package constants in `mcmaster_epg.factors`: "
      f"{REF_FACTORS_LABEL} = {REF_FACTORS_FORMULA} = {P_REF_FACTORS:.4f} (the same as the whole-chamber "
      f"factor over the two-grid factor; the factor {factors.RAYNAUD_FACTORS['whole_chamber']:g} implies "
      f"{factors.NOMINAL_COUNTED_ML['whole_chamber']:.1f} ml counted although the chamber holds "
      f"{factors.CHAMBER_ML:g} ml); {REF_VOLUME_LABEL} = {REF_VOLUME_FORMULA} = {P_REF_VOLUME:.4f} (the "
      "share of the chamber volume in the two grids when the eggs are spread evenly over the chamber). The "
      "geometric value is reported for comparison; "
      + ("every estimate of p and every interval for p in sections 1 to 3 lies above it." if above else
         "not every estimate of p or interval for p in sections 1 to 3 lies above it."))
    w(f"- Seeds: SeedSequence([{SEED}, route, combination, replicate]) with route 1 (A1), 2 (B), 3 (B'); "
      f"calibration [{SEED}, 4, combination, route (0 A, 1 B), outer replicate], inner replicates "
      f"continue that generator; A3 seeds {SEED} + 1 + combination (grids) and {SEED} + 11 + "
      f"combination (chamber); literature seeds {SEED} + 100 + data set index. SIM_SCALE {cm.SCALE:g}.")
    w()

    crit["P8"].cells = num.checked
    crit["P8"].violations = len(num.violations)
    if num.violations:
        crit["P8"].where = num.violations[0]
    clist = list(crit.values())
    over = cm.overall(clist)
    findings = []
    for label, items in (("average coverage below 0.95 - 0.01", low_avg),
                         ("worst-case coverage over the recommended range below 0.95", low_worst),
                         ("bootstrap interval of p with coverage below 0.90", cal_low)):
        if items:
            findings.append(f"- Cells with {label} ({len(items)}): "
                            + "; ".join(f"{c}: {v:.4f}" for c, v in items) + ".")
        else:
            findings.append(f"- Cells with {label}: none.")
    lines = ["# Empirical grounding of p, the share of the chamber's eggs in the two grids", ""]
    lines.append(
        "p is estimated from the recovery ratio of the built-in profiles, from the grid positives among "
        "the chamber-positive fillings of the 2013 data, and from the literature data in the repository, "
        "with bootstrap intervals; a mechanical rule gives a recommended p and range per combination, and "
        "the exact coverage of the protocol interval is computed when the true p differs from the p of the "
        f"analysis. SIM_SCALE {cm.SCALE:g}: {N_BOOT} bootstrap replicates per 2013 route, {N_LIT} per "
        f"literature fit, calibration with {N_OUT} outer and {N_IN} inner replicates. Generated by "
        "`validation/run_protocol_p_validation.py`.")
    lines.append("")
    lines.append("## 0. Summary of criteria")
    lines.append("")
    lines.append(f"Overall: {over}")
    lines.append("")
    lines += cm.criteria_table(clist)
    lines.append("")
    lines.append("Findings (computed; information, they do not fail the run):")
    lines.append("")
    lines += findings
    lines.append("")
    lines += body
    cm.write_report(OUT, lines)
    print(f"report done after {elapsed():.0f} s", flush=True)
    print("written", OUT.as_posix())
    print(f"Overall: {over}")


if __name__ == "__main__":
    main()
