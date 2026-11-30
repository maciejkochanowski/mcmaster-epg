"""Full-chain study of the intervals of the sequential reading protocol
(mcmaster_epg.protocol) when the profiles are estimated from a finite
validation study. Writes validation/PROTOCOL_CHAIN_REPORT.md (or the file
named by CHAIN_OUT).

Run from the repository root:  python validation/run_protocol_chain_validation.py

Each outer replicate (a "study") simulates the spiked validation study of
Kochanowski et al. (2013) from true method parameters (8 levels x 20
replicates; chamber C ~ NB(rC L / 15, kC), grids G | C ~ Bin(C, p) on the
same fillings or, in the arm "indep", on their own fillings, slide
S ~ NB(rS L / 7, kS)), fits the three profiles as the package fits its
built-in profiles (least squares on the per-level mean and SD of
ln(count + 1), rounded to two decimals, and percentile ranges from a
parametric bootstrap of refits), builds the protocol with the derived p and
evaluates the intervals of the field records at true EPG values: exactly
(all records with probability at least 1e-9 enumerated with scipy.stats,
independently of the package) and with a Monte Carlo cross-check. Besides the
current interval of `sequential_epg` (option E0: per-tail level alpha/4,
parameter rectangle at level 1 - alpha/2) less conservative splits of alpha,
a plug-in interval and Wilks profile-likelihood intervals are evaluated in
the harness only (the package is not changed).

Parallel layout: one pool task per study (and per reference and oracle
computation); every random number of a task comes from
SeedSequence([2029, truth, arm, index]) (bootstrap seeds from its
generate_state). The pool returns the tasks in order (imap) and the main
process aggregates them in that order, so the report is the same for any
number of processes. Processes: WORKERS, else SLURM_CPUS_PER_TASK, else the
CPUs available here (at most 8), else 2.

Environment variables: SIM_SCALE (default 1) multiplies the numbers of
studies and of field samples; CHAIN_CONFS (default 0.90,0.95,0.975) the
confidence levels; CHAIN_N_BOOT (default 1000) the bootstrap refits per
profile and study; WORKERS the number of processes; CHAIN_OUT the report file.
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
from scipy.stats import chi2  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
sys.path.insert(0, str(HERE))

import protocol_study_common as cm  # noqa: E402
from mcmaster_epg import SequentialProtocol, sequential_epg  # noqa: E402
from mcmaster_epg import protocol as P  # noqa: E402
from mcmaster_epg import validation_data as vd  # noqa: E402
from mcmaster_epg.counts import bootstrap_count_model  # noqa: E402

OUT = cm.report_path(HERE / "PROTOCOL_CHAIN_REPORT.md", "CHAIN_OUT")
SEED = 2029
CONFS = tuple(float(x) for x in os.environ.get("CHAIN_CONFS", "0.90,0.95,0.975").split(","))
N_BOOT = int(os.environ.get("CHAIN_N_BOOT", 1000))
M = cm.scaled(50)                 # field samples per (study, lam), Monte Carlo cross-check
LAMS = (10, 25, 50, 100, 200, 400)
EPS = 1e-9
Z_MAX = 4.5
Q = (0.625, 1.25, 2.5, 5.0, 10.0, 20.0, 80.0, 90.0, 95.0, 97.5, 98.75, 99.375)
RECT_LEVELS = (0.80, 0.90, 0.95, 0.975, 0.9875)
RECT_NAMES = ("rG", "rC", "kC", "rS", "kS", "Joint (all five)", "p in extreme interval")
OPTIONS = ("E0", "E2", "E3", "E4", "E5", "W0", "W3")
OPTION_TEXT = {
    "E0": ("estimate-ordered exact (current)", "alpha/4", "1 - alpha/2"),
    "E2": ("estimate-ordered exact", "0.40 alpha", "1 - 2 alpha"),
    "E3": ("estimate-ordered exact", "alpha/2", "1 - 2 alpha"),
    "E4": ("estimate-ordered exact", "alpha/2", "1 - 4 alpha"),
    "E5": ("estimate-ordered exact, plug-in", "alpha/2", "none (point values only)"),
    "W0": ("Wilks", "cut chi2(1 - alpha/2, 1)", "1 - alpha/2"),
    "W3": ("Wilks", "cut chi2(1 - alpha, 1)", "1 - 2 alpha"),
}
#: per-tail level of the E options as a multiple of alpha (for the verdict)
TAIL_MULT = {"E0": 0.25, "E2": 0.40, "E3": 0.5, "E4": 0.5, "E5": 0.5}
RECT_MULT = {"E0": 0.5, "E2": 2.0, "E3": 2.0, "E4": 4.0, "W0": 0.5, "W3": 2.0}
TRUTHS = tuple((name, cm.point_theta(sp, mx)) for name, sp, mx in cm.COMBOS) + cm.STRESS
TRUTH_NAMES = tuple(t[0] for t in TRUTHS)
ARMS = ("same", "indep")
# (truth, arm): number of studies
N_STUDIES = {(0, 0): cm.scaled(60), (1, 0): cm.scaled(60), (2, 0): cm.scaled(60),
             (3, 0): cm.scaled(60), (4, 0): cm.scaled(40), (5, 0): cm.scaled(40),
             (0, 1): cm.scaled(30), (3, 1): cm.scaled(30)}
STUDY_KEYS = tuple(N_STUDIES)
SAME_KEYS = tuple(k for k in STUDY_KEYS if k[1] == 0)


def option_params(name, conf):
    """(kind, tail or cut, rectangle level or None) of an option at conf."""
    alpha = 1.0 - conf
    if name == "E0":
        return "E", alpha / 4, round(1 - alpha / 2, 6)
    if name == "E2":
        return "E", 0.40 * alpha, round(1 - 2 * alpha, 6)
    if name == "E3":
        return "E", alpha / 2, round(1 - 2 * alpha, 6)
    if name == "E4":
        return "E", alpha / 2, round(1 - 4 * alpha, 6)
    if name == "E5":
        return "E", alpha / 2, None
    if name == "W0":
        return "W", float(chi2.ppf(1 - alpha / 2, 1)), round(1 - alpha / 2, 6)
    if name == "W3":
        return "W", float(chi2.ppf(1 - alpha, 1)), round(1 - 2 * alpha, 6)
    raise ValueError(name)


def interval_table(protocol, conf, name, records):
    """{(stage, count): (est, lo, hi)} of an option for the records, the number
    of guard activations (W options) and of intervals not containing the
    estimate after the guard."""
    kind, par, level = option_params(name, conf)
    thetas = cm.protocol_thetas(protocol, level)
    point = P._point_theta(protocol)
    f = protocol.factors
    table, guards, outside = {}, 0, 0
    for s, c in records:
        if kind == "E":
            est, lo, hi = cm.interval_E_thetas(thetas, point, f, s, c, par)
        else:
            est, lo, hi, guard, _, _ = cm.interval_W_thetas(thetas, point, f, s, c, par)
            guards += bool(guard)
        if lo > est * (1 + cm.REL) or hi < est * (1 - cm.REL) or not (
                math.isfinite(lo) and math.isfinite(hi)):
            outside += 1
        table[(s, c)] = (est, lo, hi)
    return table, guards, outside


def enum_records(theta):
    return sorted(cm.record_set(theta, LAMS, EPS))


# ---------------------------------------------------------------- pool tasks
def reference_task(combo):
    """Check CH1 (harness against the package) and the coverage of option E0
    with the built-in protocol as analysis protocol, truth at its point values."""
    _, sp, mx = cm.COMBOS[combo]
    builtin = cm.builtin_protocol(sp, mx)
    plain = cm.without_ranges(builtin)
    checks = []
    for conf in (0.90, 0.95, 0.975):
        alpha = 1.0 - conf
        for label, prot in (("ranges", builtin), ("no ranges", plain)):
            for s, c in cm.STANDARD:
                if label == "ranges":
                    mine = cm.interval_E(prot, s, c, alpha / 4, 1 - alpha / 2)
                else:
                    mine = cm.interval_E(prot, s, c, alpha / 2, None)
                r = sequential_epg(s, c, prot, conf)
                ref = (r.epg, r.ci_low, r.ci_high)
                rel = max(abs(a - b) / max(abs(a), abs(b)) if max(abs(a), abs(b)) > 0 else 0.0
                          for a, b in zip(mine, ref))
                checks.append((f"{cm.COMBOS[combo][0]}, {label}, conf {cm.conf_label(conf)}, "
                               f"record ({s}, {c})", rel))
    theta = TRUTHS[combo][1]
    records = enum_records(theta)
    cov = np.zeros((len(CONFS), len(LAMS)))
    wid = np.zeros((len(CONFS), len(LAMS)))
    om = np.zeros(len(LAMS))
    for ci, conf in enumerate(CONFS):
        table, _, _ = interval_table(builtin, conf, "E0", records)
        for li, lam in enumerate(LAMS):
            share, c, w, o = cm.exact_cell(theta, lam, table, EPS)
            cov[ci, li], wid[ci, li], om[li] = c.sum(), w.sum(), o
    return {"kind": "ref", "combo": combo, "checks": checks, "cov": cov, "wid": wid, "om": om}


def oracle_task(truth, ci):
    """Interval with known parameters (no ranges, tail alpha/2) at the truth."""
    theta = TRUTHS[truth][1]
    conf = CONFS[ci]
    prot = cm.truth_protocol(theta)
    records = enum_records(theta)
    alpha = 1.0 - conf
    table = {(s, c): cm.interval_E(prot, s, c, alpha / 2, None) for s, c in records}
    cov = np.zeros((len(LAMS), 4))
    wid = np.zeros((len(LAMS), 4))
    share = np.zeros((len(LAMS), 4))
    om = np.zeros(len(LAMS))
    for li, lam in enumerate(LAMS):
        share[li], cov[li], wid[li], om[li] = cm.exact_cell(theta, lam, table, EPS)
    return {"kind": "oracle", "truth": truth, "ci": ci, "cov": cov, "wid": wid, "share": share,
            "om": om}


def study_task(truth, arm, index):
    """One outer replicate: simulate the validation study, fit the profiles,
    build the protocol and evaluate every (conf, option) at the truth."""
    theta0 = TRUTHS[truth][1]
    r_c0, k_c0, r_s0, k_s0, p0 = theta0
    ss = np.random.SeedSequence([SEED, truth, arm, index])
    rng = np.random.default_rng(ss)
    data = cm.draw_validation(rng, theta0, arm)
    fits = [cm.fit_variant(x, f) for x, f in zip(data, cm.FACTORS)]
    seeds = ss.generate_state(4)
    boots = [bootstrap_count_model(fit, vd.LEVELS, vd.N_REPLICATES, n_boot=N_BOOT,
                                   seed=int(seeds[i])) for i, fit in enumerate(fits)]
    profiles = cm.build_profiles(fits, boots, Q)
    p_raw = (cm.F2 / cm.F1) * fits[0].recovery / fits[1].recovery
    est = np.array([fits[0].recovery, fits[0].k, fits[1].recovery, fits[1].k,
                    fits[2].recovery, fits[2].k, p_raw])
    base = {"kind": "study", "truth": truth, "arm": arm, "index": index, "est": est}
    try:
        protocol = SequentialProtocol(profiles)
    except ValueError:
        base["failed"] = True
        return base
    base["failed"] = False
    # field samples for the Monte Carlo cross-check: the same generator,
    # continuing after the validation draws, in the order of LAMS
    field = [cm.draw_field(rng, theta0, lam, M) for lam in LAMS]

    # rectangle diagnostics
    r_g0 = p0 * r_c0 * cm.F1 / cm.F2
    rect = np.zeros((len(RECT_LEVELS), len(RECT_NAMES)), dtype=bool)
    for li, level in enumerate(RECT_LEVELS):
        (g_lo, g_hi), _ = profiles[0].ranges(level)
        (c_lo, c_hi), (kc_lo, kc_hi) = profiles[1].ranges(level)
        (s_lo, s_hi), (ks_lo, ks_hi) = profiles[2].ranges(level)
        ins = [cm.box_contains(g_lo, g_hi, r_g0), cm.box_contains(c_lo, c_hi, r_c0),
               cm.box_contains(kc_lo, kc_hi, k_c0), cm.box_contains(s_lo, s_hi, r_s0),
               cm.box_contains(ks_lo, ks_hi, k_s0)]
        p_ext = (cm.F2 / cm.F1) * g_lo / c_hi <= p0 <= (cm.F2 / cm.F1) * g_hi / c_lo
        rect[li] = ins + [all(ins), p_ext]

    records = set(enum_records(theta0))
    for st, ct in field:
        records.update(zip(st.tolist(), ct.tolist()))
    records = sorted(records)
    shape = (len(CONFS), len(OPTIONS), len(LAMS))
    cov = np.zeros(shape + (4,))
    wid = np.zeros(shape + (4,))
    mc = np.zeros(shape, dtype=np.int64)
    om = np.zeros(len(LAMS))
    guards = outside = missing = intervals = 0
    for ci, conf in enumerate(CONFS):
        for oi, name in enumerate(OPTIONS):
            table, g, o = interval_table(protocol, conf, name, records)
            guards += g
            outside += o
            intervals += len(table)
            for li, lam in enumerate(LAMS):
                st, ct, _, _ = cm.enumerate_records(theta0, lam, EPS)
                missing += sum((s, c) not in table for s, c in zip(st.tolist(), ct.tolist()))
                _, cov[ci, oi, li], wid[ci, oi, li], om[li] = cm.exact_cell(theta0, lam, table, EPS)
                fs, fc = field[li]
                hits = 0
                for s, c in zip(fs.tolist(), fc.tolist()):
                    _, lo, hi = table[(s, c)]
                    hits += lo <= lam <= hi
                mc[ci, oi, li] = hits
    base.update({"p": float(protocol.p), "rect": rect, "cov": cov, "wid": wid, "mc": mc,
                 "om": om, "guards": guards, "outside": outside, "missing": missing,
                 "intervals": intervals, "records": len(records)})
    return base


def run_task(task):
    kind = task[0]
    if kind == "ref":
        return reference_task(task[1])
    if kind == "oracle":
        return oracle_task(task[1], task[2])
    return study_task(*task[1:])


# ---------------------------------------------------------------- main
def main():
    start = time.perf_counter()

    def elapsed():
        return time.perf_counter() - start

    n_proc = cm.processes()
    n_conf, n_opt, n_lam = len(CONFS), len(OPTIONS), len(LAMS)
    # the long study tasks first, then the reference and oracle computations
    study_tasks = [("study", t, a, j) for (t, a) in STUDY_KEYS for j in range(N_STUDIES[(t, a)])]
    tasks = list(study_tasks)
    tasks += [("ref", i) for i in range(len(cm.COMBOS))]
    tasks += [("oracle", t, ci) for t in range(len(TRUTHS)) for ci in range(n_conf)]
    n_studies = len(study_tasks)
    print(f"SIM_SCALE {cm.SCALE:g}, CHAIN_CONFS {','.join(cm.conf_label(c) for c in CONFS)}, "
          f"CHAIN_N_BOOT {N_BOOT}, M {M}; {len(tasks)} tasks ({n_studies} studies) on "
          f"{n_proc} processes", flush=True)
    results = []
    done_studies = 0
    next_mark = 0.05
    with Pool(n_proc) as pool:
        for res in pool.imap(run_task, tasks, chunksize=1):
            results.append(res)
            if res["kind"] == "study":
                done_studies += 1
                frac = done_studies / n_studies
                if frac >= next_mark - 1e-12 or done_studies == n_studies:
                    t = elapsed()
                    eta = t / frac - t
                    print(f"studies {done_studies}/{n_studies} ({100 * frac:.0f}%) after "
                          f"{t:.0f} s, ETA {eta:.0f} s", flush=True)
                    while next_mark <= frac + 1e-12:
                        next_mark += 0.05
            elif res["kind"] == "ref":
                print(f"reference {cm.COMBOS[res['combo']][0]} done after {elapsed():.0f} s",
                      flush=True)
    print(f"all tasks done after {elapsed():.0f} s", flush=True)

    refs = {r["combo"]: r for r in results if r["kind"] == "ref"}
    oracles = {(r["truth"], r["ci"]): r for r in results if r["kind"] == "oracle"}
    studies = {k: [] for k in STUDY_KEYS}
    failed = {k: 0 for k in STUDY_KEYS}
    for r in results:
        if r["kind"] != "study":
            continue
        key = (r["truth"], r["arm"])
        if r["failed"]:
            failed[key] += 1
        else:
            studies[key].append(r)

    # exact shares and omitted mass at the truths (do not depend on the study)
    share = {}
    omitted = {}
    for t, (_, theta) in enumerate(TRUTHS):
        for li, lam in enumerate(LAMS):
            st, _, pr, om = cm.enumerate_records(theta, lam, EPS)
            share[(t, li)] = np.array([float(pr[st == s].sum()) for s in range(4)])
            omitted[(t, li)] = om
    max_omitted = max(omitted.values())

    # ------------------------------------------------------------ aggregation
    agg = {}
    for key in STUDY_KEYS:
        rows = studies[key]
        n = len(rows)
        a = {"n": n, "failed": failed[key]}
        if n:
            cov = np.array([r["cov"] for r in rows])          # (n, conf, opt, lam, stage)
            wid = np.array([r["wid"] for r in rows])
            marg = cov.sum(axis=-1)
            a["mean"] = marg.mean(axis=0)
            a["se"] = (marg.std(axis=0, ddof=1) / math.sqrt(n)) if n > 1 else np.zeros_like(a["mean"])
            a["p5"] = np.percentile(marg, 5, axis=0)
            a["width"] = wid.sum(axis=-1).mean(axis=0)
            cond = np.full(cov.shape[1:], np.nan)
            for li in range(n_lam):
                sh = share[(key[0], li)]
                for s in range(4):
                    if sh[s] >= 1e-6:
                        cond[:, :, li, s] = (cov[:, :, :, li, s] / sh[s]).mean(axis=0)
            a["cond"] = cond
            mc = np.array([r["mc"] for r in rows])             # (n, conf, opt, lam)
            x = mc.sum(axis=0).astype(float)
            mu = (M * marg).sum(axis=0)
            v = (M * marg * (1 - marg)).sum(axis=0)
            a["sim"] = x / (n * M)
            a["z"] = (x - mu) / np.sqrt(np.maximum(v, 1.0))
            a["est"] = np.array([r["est"] for r in rows])
            a["rect"] = np.array([r["rect"] for r in rows]).mean(axis=0)
            a["guards"] = sum(r["guards"] for r in rows)
            a["outside"] = sum(r["outside"] for r in rows)
            a["missing"] = sum(r["missing"] for r in rows)
            a["intervals"] = sum(r["intervals"] for r in rows)
            a["payload_bad"] = sum(int(not np.all(np.isfinite(r["cov"])))
                                   + int(not np.all(np.isfinite(r["wid"])))
                                   + int(not all(math.isfinite(r["est"][j]) for j in (0, 2, 4, 6)))
                                   for r in rows)
        agg[key] = a
    ci95 = CONFS.index(0.95) if 0.95 in CONFS else None
    oi = {name: i for i, name in enumerate(OPTIONS)}

    def oracle_width(t, ci, li):
        return float(oracles[(t, ci)]["wid"][li].sum())

    def cond_cov(a, ci, o, li, s):
        v = a["cond"][ci, o, li, s]
        return None if math.isnan(v) else float(v)

    def tl(t):
        return TRUTH_NAMES[t]

    # ------------------------------------------------------------ criteria
    crit = {
        "CH1": cm.Criterion("CH1", "Harness `interval_E` equals `sequential_epg` (12 standard records, "
                            "built-in protocols with and without ranges, conf 0.90, 0.95, 0.975), "
                            "relative difference <= 1e-9"),
        "CH2": cm.Criterion("CH2", "Enumeration omitted mass <= 1e-5, every (truth, lam)"),
        "CH3": cm.Criterion("CH3", f"Monte Carlo against exact, pooled over the studies, every (truth, "
                            f"arm same, conf, option, lam), abs z <= {Z_MAX:g}"),
        "CH4": cm.Criterion("CH4", "Interval with known parameters: exact coverage + omitted mass "
                            ">= conf - 1e-9, every (truth, lam, conf)"),
        "CH5": cm.Criterion("CH5", "Failed studies (derived p >= 1), share per truth and arm <= 0.01"),
        "CH6": cm.Criterion("CH6", "Every table value finite (k = inf only in the k columns)", "count"),
        "CH7": cm.Criterion("CH7", "Reference (built-in profile, truth at its point values): exact "
                            "coverage + omitted mass >= conf - 1e-9 at every lam"),
        "CH8": cm.Criterion("CH8", "After the guard every interval contains the point estimate "
                            "(relative 1e-9), E and W options; no failed lookup", "count"),
        "I1": cm.Criterion("I1", "Decision rule of section 7 evaluated (information)", "info"),
    }
    for combo, r in refs.items():
        for where, rel in r["checks"]:
            crit["CH1"].margin(cm.REL - rel, where)
    for (t, li), om in omitted.items():
        crit["CH2"].margin(1e-5 - om, f"{tl(t)}, lam {LAMS[li]}")
    for key in SAME_KEYS:
        a = agg[key]
        if not a["n"]:
            continue
        for ci, conf in enumerate(CONFS):
            for o, name in enumerate(OPTIONS):
                for li, lam in enumerate(LAMS):
                    crit["CH3"].margin(Z_MAX - abs(a["z"][ci, o, li]),
                                       f"{tl(key[0])}, conf {cm.conf_label(conf)}, {name}, lam {lam}")
    for (t, ci), r in oracles.items():
        for li, lam in enumerate(LAMS):
            crit["CH4"].margin(r["cov"][li].sum() + r["om"][li] - (CONFS[ci] - 1e-9),
                               f"{tl(t)}, lam {lam}, conf {cm.conf_label(CONFS[ci])}")
    for key in STUDY_KEYS:
        total = N_STUDIES[key]
        crit["CH5"].margin(0.01 - failed[key] / total, f"{tl(key[0])}, arm {ARMS[key[1]]}")
    for combo, r in refs.items():
        for ci, conf in enumerate(CONFS):
            for li, lam in enumerate(LAMS):
                crit["CH7"].margin(r["cov"][ci, li] + r["om"][li] - (conf - 1e-9),
                                   f"{cm.COMBOS[combo][0]}, lam {lam}, conf {cm.conf_label(conf)}")
    ch8_cells = ch8_bad = 0
    for key in STUDY_KEYS:
        a = agg[key]
        if a["n"]:
            ch8_cells += a["intervals"]
            ch8_bad += a["outside"] + a["missing"]
            if a["outside"] + a["missing"] and crit["CH8"].where == "-":
                crit["CH8"].where = f"{tl(key[0])}, arm {ARMS[key[1]]}"
    crit["CH8"].cells = ch8_cells
    crit["CH8"].violations = ch8_bad

    # ------------------------------------------------------------ decision rule
    width_ratio = {}
    for key in STUDY_KEYS:
        a = agg[key]
        if a["n"]:
            width_ratio[key] = a["width"] / a["width"][:, [oi["E0"]], :]
    rule = {}
    for ci, conf in enumerate(CONFS):
        for o, name in enumerate(OPTIONS):
            res = {"a": True, "b": True, "c": True, "fa": None, "fb": None, "fc": None}
            lowest_mean = lowest_lb = lowest_cond = None
            ratios = []
            for key in SAME_KEYS:
                a = agg[key]
                if not a["n"]:
                    res["a"] = res["b"] = False
                    res["fa"] = res["fa"] or f"{tl(key[0])}: no studies"
                    continue
                for li, lam in enumerate(LAMS):
                    m, s_ = float(a["mean"][ci, o, li]), float(a["se"][ci, o, li])
                    lb = m - 2 * s_
                    thr = conf - (0.02 if lam == 10 else 0.01)
                    if lam >= 25 and (lowest_mean is None or m < lowest_mean[0]):
                        lowest_mean = (m, f"{tl(key[0])}, lam {lam}")
                    if lowest_lb is None or lb < lowest_lb[0]:
                        lowest_lb = (lb, f"{tl(key[0])}, lam {lam}")
                    if lb < thr and res["a"]:
                        res["a"] = False
                        res["fa"] = f"(a) {tl(key[0])}, lam {lam}: {lb:.4f} < {thr:.4f}"
                    for st in range(4):
                        if share[(key[0], li)][st] >= 0.20:
                            v = cond_cov(a, ci, o, li, st)
                            if lowest_cond is None or v < lowest_cond[0]:
                                lowest_cond = (v, f"{tl(key[0])}, lam {lam}, {cm.stage_label(st)}")
                            if v < conf - 0.05 and res["b"]:
                                res["b"] = False
                                res["fb"] = (f"(b) {tl(key[0])}, lam {lam}, {cm.stage_label(st)}: "
                                             f"{v:.4f} < {conf - 0.05:.4f}")
                    ratios.append(float(width_ratio[key][ci, o, li]))
            res["ratio"] = float(np.mean(ratios)) if ratios else None
            if res["ratio"] is None or res["ratio"] > 0.90:
                res["c"] = False
                res["fc"] = ("(c) mean width ratio " + ("-" if res["ratio"] is None else
                                                        f"{res['ratio']:.4f}") + " > 0.90")
            res["ok"] = res["a"] and res["b"] and res["c"]
            res["lowest_mean"], res["lowest_lb"], res["lowest_cond"] = lowest_mean, lowest_lb, lowest_cond
            rule[(ci, name)] = res
    candidates = []
    for o, name in enumerate(OPTIONS):
        if name == "E0":
            continue
        if all(rule[(ci, name)]["ok"] for ci in range(n_conf)):
            candidates.append((float(np.mean([rule[(ci, name)]["ratio"] for ci in range(n_conf)])),
                               o, name))
    if candidates:
        best = min(candidates)
        bname = best[2]
        tail_txt = (f"{TAIL_MULT[bname]:g} alpha" if bname in TAIL_MULT else "Wilks cut-off")
        rect_txt = (f"rectangle level 1 - {RECT_MULT[bname]:g} alpha" if bname in RECT_MULT
                    else "no rectangle")
        verdict = (f"A package option is justified: {bname} (per-tail level {tail_txt}, {rect_txt}), "
                   f"mean width {best[0]:.2f} of the current")
        if bname.startswith("W"):
            verdict = (f"A package option is justified: {bname} ({OPTION_TEXT[bname][1]}, "
                       f"{rect_txt}), mean width {best[0]:.2f} of the current")
        crit["I1"].summary = f"{bname} justified"
    else:
        verdict = "No package option is justified: keep the current split (E0)"
        crit["I1"].summary = "none justified"
    crit["I1"].cells = sum(1 for (ci, name) in rule if name != "E0")

    # ------------------------------------------------------------ report body
    num = cm.Numbers()
    body = []

    def w(text=""):
        body.append(text)

    def conf_cols(values):
        return " | ".join(values)

    # 1
    w("## 1. Design and true parameters")
    w()
    w("True parameters (rG = p rC f1 / f2 is the grid recovery implied by p):")
    w()
    w("| Truth | rG | rC | kC | rS | kS | p |")
    w("|---|---:|---:|---:|---:|---:|---:|")
    for name, (r_c, k_c, r_s, k_s, p) in TRUTHS:
        w(f"| {name} | {num.fix(p * r_c * cm.F1 / cm.F2)} | {num.fix(r_c)} | {num.kval(k_c)} | "
          f"{num.fix(r_s)} | {num.kval(k_s)} | {num.fix(p)} |")
    w()
    w("Analysis options (harness only; alpha = 1 - conf; values at conf 0.95):")
    w()
    w("| Option | Interval | Per-tail level t (or cut-off) | Rectangle level L | t or cut at 0.95 | L at 0.95 |")
    w("|---|---|---|---|---:|---:|")
    for name in OPTIONS:
        kind, par, level = option_params(name, 0.95)
        text, t_txt, l_txt = OPTION_TEXT[name]
        w(f"| {name} | {text} | {t_txt} | {l_txt} | {num.sig(par, 6)} | "
          f"{'-' if level is None else num.sig(level, 6)} |")
    w()
    w("| Truth | Arm | Studies | Failed (derived p >= 1) |")
    w("|---|---|---:|---:|")
    for key in STUDY_KEYS:
        w(f"| {tl(key[0])} | {ARMS[key[1]]} | {N_STUDIES[key]} | {failed[key]} |")
    w()
    w(f"- lam grid: {', '.join(str(x) for x in LAMS)}; confidence levels: "
      f"{', '.join(cm.conf_label(c) for c in CONFS)}.")
    w(f"- Field samples per (study, lam), Monte Carlo cross-check: M = {M}; bootstrap refits per "
      f"profile and study: {N_BOOT}; percentile levels of the ranges: {', '.join(f'{q:g}' for q in Q)}.")
    w(f"- Seeds: SeedSequence([{SEED}, truth, arm, index]) per study (truth 0-5 in the order of the "
      "table above, arm 0 same, 1 indep); bootstrap seeds int(generate_state(4)[i]), i = 0 grids, "
      "1 chamber, 2 slide.")
    w(f"- EPS (enumeration threshold) {EPS:g}; SIM_SCALE {cm.SCALE:g}.")
    w()

    # 2
    w("## 2. Profile estimation and coverage of the parameter rectangle")
    w()
    w("Arm same. k rows: mean and SD over the studies with a finite estimate; share of studies "
      "with k = inf (Poisson fit).")
    w()
    w("| Truth | Parameter | True value | Mean of estimate | SD | 2.5th percentile | 97.5th percentile | Share k = inf |")
    w("|---|---|---:|---:|---:|---:|---:|---:|")
    est_index = {"rG": 0, "rC": 2, "kC": 3, "rS": 4, "kS": 5, "p": 6}
    for key in SAME_KEYS:
        t = key[0]
        a = agg[key]
        r_c, k_c, r_s, k_s, p = TRUTHS[t][1]
        truth_vals = {"rG": p * r_c * cm.F1 / cm.F2, "rC": r_c, "kC": k_c, "rS": r_s, "kS": k_s, "p": p}
        for par in ("rG", "rC", "kC", "rS", "kS", "p"):
            if not a["n"]:
                w(f"| {tl(t)} | {par} | - | - | - | - | - | - |")
                continue
            x = a["est"][:, est_index[par]]
            is_k = par.startswith("k")
            fin = x[np.isfinite(x)]
            mean = float(fin.mean()) if fin.size else None
            sd = float(fin.std(ddof=1)) if fin.size > 1 else (0.0 if fin.size else None)
            if is_k:
                q_lo, q_hi = cm.percentiles_inf(x, [2.5, 97.5])
                w(f"| {tl(t)} | {par} | {num.kval(truth_vals[par])} | {num.kval(mean)} | "
                  f"{num.kval(sd)} | {num.kval(q_lo)} | {num.kval(q_hi)} | "
                  f"{num.fix(np.mean(np.isinf(x)))} |")
            else:
                q_lo, q_hi = np.percentile(x, [2.5, 97.5])
                w(f"| {tl(t)} | {par} | {num.fix(truth_vals[par])} | {num.fix(mean)} | "
                  f"{num.fix(sd)} | {num.fix(q_lo)} | {num.fix(q_hi)} | - |")
    w()
    w("Share of studies whose percentile range at the level contains the true value (rG from the "
      "grid profile, rC and kC from the chamber, rS and kS from the slide; joint: all five; p: "
      "inside [0.3 rG_lo / rC_hi, 0.3 rG_hi / rC_lo]).")
    w()
    w("| Truth | Level | rG | rC | kC | rS | kS | Joint (all five) | p in extreme interval |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for key in SAME_KEYS:
        a = agg[key]
        for li, level in enumerate(RECT_LEVELS):
            if not a["n"]:
                w(f"| {tl(key[0])} | {level:g} | " + " | ".join("-" for _ in RECT_NAMES) + " |")
                continue
            w(f"| {tl(key[0])} | {level:g} | "
              + " | ".join(num.fix(a["rect"][li, j]) for j in range(len(RECT_NAMES))) + " |")
    w()

    # 3
    w("## 3. Coverage of the current interval, marginal")
    w()
    w("Option E0 (the interval of `sequential_epg`), arm same. Coverage: mean over the studies of the "
      "exact coverage of the study's interval at the truth; SE: SD over the studies / sqrt(n); 5th "
      "percentile over the studies; simulated: share of covering field samples pooled over the "
      "studies; z as in CH3.")
    w()
    w("| Truth | lam | Coverage 0.90 | Coverage 0.95 | Coverage 0.975 | SE (0.95) | 5th percentile of studies (0.95) | Simulated 0.95 | z |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    o0 = oi["E0"]
    for key in SAME_KEYS:
        a = agg[key]
        for li, lam in enumerate(LAMS):
            cols = []
            for c in (0.90, 0.95, 0.975):
                if c in CONFS and a["n"]:
                    cols.append(num.fix(a["mean"][CONFS.index(c), o0, li]))
                else:
                    cols.append("-")
            if ci95 is not None and a["n"]:
                extra = [num.fix(a["se"][ci95, o0, li]), num.fix(a["p5"][ci95, o0, li]),
                         num.fix(a["sim"][ci95, o0, li]), num.fix(a["z"][ci95, o0, li], 2)]
            else:
                extra = ["-"] * 4
            w(f"| {tl(key[0])} | {lam} | {conf_cols(cols)} | {conf_cols(extra)} |")
    w()

    # 4
    w("## 4. Coverage of the current interval by stage")
    w()
    w("Option E0, arm same. Share: exact probability of the stage at the truth; coverage: mean over "
      "the studies of the coverage among the records of the stage (\"-\" when the share is below 1e-6).")
    lows_chain = {}
    for ci, conf in enumerate(CONFS):
        w()
        w(f"### Confidence {cm.conf_label(conf)}")
        w()
        w("| Truth | lam | Stage 1 share | Stage 1 coverage | Stage 2 share | Stage 2 coverage | Stage 3 share | Stage 3 coverage | Negative share | Negative coverage |")
        w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for key in SAME_KEYS:
            a = agg[key]
            for li, lam in enumerate(LAMS):
                sh = share[(key[0], li)]
                parts = []
                for st in (1, 2, 3, 0):
                    v = cond_cov(a, ci, o0, li, st) if a["n"] else None
                    parts += [num.fix(sh[st]), "-" if v is None else num.fix(v)]
                w(f"| {tl(key[0])} | {lam} | {' | '.join(parts)} |")
        w()
        for label, source in (("chain (option E0)", "chain"), ("known-parameter interval", "oracle")):
            for floor in (0.20, 0.10, 0.05):
                best = None
                for key in SAME_KEYS:
                    t = key[0]
                    a = agg[key]
                    for li, lam in enumerate(LAMS):
                        sh = share[(t, li)]
                        for st in range(4):
                            if sh[st] < floor:
                                continue
                            if source == "chain":
                                if not a["n"]:
                                    continue
                                v = cond_cov(a, ci, o0, li, st)
                            else:
                                v = float(oracles[(t, ci)]["cov"][li, st] / sh[st])
                            if best is None or v < best[0]:
                                best = (v, f"{tl(t)}, lam {lam}, {cm.stage_label(st)}")
                if best is None:
                    w(f"- Lowest conditional coverage, {label}, stages with share >= {floor:.2f}: none.")
                else:
                    w(f"- Lowest conditional coverage, {label}, stages with share >= {floor:.2f}: "
                      f"{num.fix(best[0])} ({best[1]}).")
                if source == "chain":
                    lows_chain[(ci, floor)] = best
    w()

    # 5
    w("## 5. Width of the current interval")
    w()
    w("Mean width (probability-weighted ci_high - ci_low over the records at the truth), option E0, "
      "arm same, mean over the studies; oracle: the interval with known parameters (no ranges, tail "
      "alpha/2).")
    w()
    w("| Truth | lam | Oracle width (known parameters, 0.95) | Chain width 0.90 | Chain width 0.95 | Chain width 0.975 | Ratio chain/oracle (0.95) |")
    w("|---|---:|---:|---:|---:|---:|---:|")
    for key in SAME_KEYS:
        t = key[0]
        a = agg[key]
        for li, lam in enumerate(LAMS):
            ow = num.fix(oracle_width(t, ci95, li), 1) if ci95 is not None else "-"
            cols = []
            for c in (0.90, 0.95, 0.975):
                if c in CONFS and a["n"]:
                    cols.append(num.fix(a["width"][CONFS.index(c), o0, li], 1))
                else:
                    cols.append("-")
            ratio = (num.fix(a["width"][ci95, o0, li] / oracle_width(t, ci95, li), 2)
                     if ci95 is not None and a["n"] else "-")
            w(f"| {tl(t)} | {lam} | {ow} | {conf_cols(cols)} | {ratio} |")
    w()

    # 6
    w("## 6. Alternatives to the split of alpha and the rectangle level")
    w()
    c6 = ci95 if ci95 is not None else 0
    w(f"Confidence {cm.conf_label(CONFS[c6])}, arm same. Each cell: mean coverage / ratio of the mean "
      "width to that of E0.")
    w()
    w("| Truth | lam | " + " | ".join(OPTIONS) + " |")
    w("|---|---:|" + "---:|" * len(OPTIONS))
    for key in SAME_KEYS:
        a = agg[key]
        for li, lam in enumerate(LAMS):
            if not a["n"]:
                w(f"| {tl(key[0])} | {lam} | " + " | ".join("-" for _ in OPTIONS) + " |")
                continue
            cells = [f"{num.fix(a['mean'][c6, o, li])} / {num.fix(width_ratio[key][c6, o, li], 2)}"
                     for o in range(n_opt)]
            w(f"| {tl(key[0])} | {lam} | {' | '.join(cells)} |")
    w()
    w("Summary over the six truths (arm same) and the lam grid; (a), (b), (c) as in section 7 "
      "(evaluated for E0 too, for comparison).")
    w()
    w("| Conf | Option | Lowest mean coverage (lam >= 25) | Lowest lower bound (mean - 2 SE) | Lowest conditional coverage (share >= 0.20) | Mean width ratio to E0 | (a) | (b) | (c) |")
    w("|---:|---|---:|---:|---:|---:|---|---|---|")

    def okf(x):
        return "ok" if x else "fail"

    for ci, conf in enumerate(CONFS):
        for name in OPTIONS:
            r = rule[(ci, name)]
            lm = "-" if r["lowest_mean"] is None else f"{num.fix(r['lowest_mean'][0])} ({r['lowest_mean'][1]})"
            lb = "-" if r["lowest_lb"] is None else f"{num.fix(r['lowest_lb'][0])} ({r['lowest_lb'][1]})"
            lc = "-" if r["lowest_cond"] is None else f"{num.fix(r['lowest_cond'][0])} ({r['lowest_cond'][1]})"
            ratio = "-" if r["ratio"] is None else num.fix(r["ratio"], 2)
            w(f"| {cm.conf_label(conf)} | {name} | {lm} | {lb} | {lc} | {ratio} | {okf(r['a'])} | "
              f"{okf(r['b'])} | {okf(r['c'])} |")
    w()

    # 7
    w("## 7. Recommendation for a package option")
    w()
    w("Rule (fixed before the run, applied as written; truths: the four combinations and the two "
      "stress truths, arm same; every option except E0 and every conf):")
    w()
    w("- (a) coverage: for every truth and every lam >= 25, mean - 2 SE >= conf - 0.01; for lam = 10, "
      "mean - 2 SE >= conf - 0.02;")
    w("- (b) stages: for every truth, lam and stage with exact share >= 0.20, conditional coverage "
      ">= conf - 0.05;")
    w("- (c) width: mean over the truths and lam of (mean width of the option / mean width of E0) "
      "<= 0.90.")
    w()
    w("An option is acceptable at conf when (a), (b) and (c) hold. The recommended option is the one "
      "acceptable at every conf with the smallest value of (c) (averaged over the confidence levels; "
      "ties: the earlier option in the table of section 1).")
    w()
    w("| Option | Conf | (a) | (b) | (c) | First failing cell |")
    w("|---|---:|---|---|---|---|")
    for name in OPTIONS:
        if name == "E0":
            continue
        for ci, conf in enumerate(CONFS):
            r = rule[(ci, name)]
            first = "; ".join(x for x in (r["fa"], r["fb"], r["fc"]) if x) or "-"
            w(f"| {name} | {cm.conf_label(conf)} | {okf(r['a'])} | {okf(r['b'])} | {okf(r['c'])} | "
              f"{first} |")
    w()
    w(f"Verdict: {verdict}.")
    w()

    # 8
    w("## 8. Sensitivity: grids read on separate fillings")
    w()
    w("Arm indep: the grids of the validation study are a separate draw NB(p rC L / 15, kC), not the "
      "binomial thinning of the chamber counts; the analysis is unchanged. Coverage at conf 0.95.")
    w()
    w("| Truth | Arm | SD of p-hat | Share k-hat = inf (chamber) | Coverage E0 (0.95), lam 25 | lam 100 | lam 400 | Coverage E3 (0.95), lam 25 | lam 100 | lam 400 |")
    w("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for t in (0, 3):
        for arm in (0, 1):
            a = agg[(t, arm)]
            if not a["n"]:
                w(f"| {tl(t)} | {ARMS[arm]} | " + " | ".join("-" for _ in range(8)) + " |")
                continue
            ph = a["est"][:, 6]
            sd = float(ph.std(ddof=1)) if ph.size > 1 else 0.0
            kinf = float(np.mean(np.isinf(a["est"][:, 3])))
            cols = []
            for name in ("E0", "E3"):
                for lam in (25, 100, 400):
                    li = LAMS.index(lam)
                    cols.append(num.fix(a["mean"][ci95, oi[name], li]) if ci95 is not None else "-")
            w(f"| {tl(t)} | {ARMS[arm]} | {num.fix(sd)} | {num.fix(kinf)} | {' | '.join(cols)} |")
    w()

    # 9
    w("## 9. Reference: the built-in profile as analysis protocol")
    w()
    w("Analysis with the built-in protocol (ranges from the published 2013 bootstrap), truth at its "
      "point values, option E0 (= `sequential_epg`), exact values (design R of `PROTOCOL_REPORT.md` "
      "section 4).")
    w()
    w("| Combination | lam | Exact 0.90 | Exact 0.95 | Exact 0.975 | Mean width 0.95 |")
    w("|---|---:|---:|---:|---:|---:|")
    for combo in range(len(cm.COMBOS)):
        r = refs[combo]
        for li, lam in enumerate(LAMS):
            cols = [num.fix(r["cov"][CONFS.index(c), li]) if c in CONFS else "-" for c in (0.90, 0.95, 0.975)]
            wd = num.fix(r["wid"][ci95, li], 1) if ci95 is not None else "-"
            w(f"| {cm.COMBOS[combo][0]} | {lam} | {conf_cols(cols)} | {wd} |")
    w()

    # 10
    guards = sum(agg[k]["guards"] for k in STUDY_KEYS if agg[k]["n"])
    w("## 10. Notes")
    w()
    w("- Chain coverage of a study: exact probability, at the true parameters and true EPG lam, that "
      "the interval computed with the study's estimated profiles contains lam (sum over all records with "
      f"probability >= {EPS:g}); the tables give its mean over the studies. Stage share: exact "
      "probability of the stage at the truth; conditional coverage of a stage: mean over the studies "
      "of the coverage among the records of that stage.")
    w("- SE: SD over the studies (n - 1; 0 for a single study) / sqrt(n). CH3: x = covering field "
      "samples pooled over the studies of a truth, mu = sum of M c_study, v = sum of M c_study "
      "(1 - c_study), z = (x - mu) / sqrt(max(v, 1)).")
    w("- Rectangle diagnostics: a truth of k = inf lies in a range with an infinite upper end and "
      "outside a range with a finite upper end.")
    w(f"- Enumeration: records with probability >= {EPS:g} (scipy.stats pmfs: stage 1 G ~ NB(p mC, kC), "
      "stage 2 P(C = c) (1 - p)^c, stage 3 P(C = 0) P(S = s), negative P(C = 0) P(S = 0)); the true "
      f"coverage lies in [value, value + omitted mass]; largest omitted mass {max_omitted:.3g}.")
    w(f"- Guard activations of the Wilks options (the envelope did not contain the point estimate and "
      f"was enlarged to it): {guards}.")
    w("- Decision rule: (a) the mean coverage must not fall clearly (2 SE) below the nominal level by "
      "more than 0.01 (0.02 at lam 10, where the grid of records is coarse); (b) a stage that occurs in "
      "at least 20% of the samples must be covered nearly as often as nominal; (c) a change of the "
      "package is worth it only if the intervals become at least 10% narrower on average.")
    w("- Studies are fitted as the package fits the built-in profiles: least squares on the per-level "
      "mean and SD of ln(count + 1) rounded to two decimals (`fit_count_model`), and percentile ranges "
      f"from {N_BOOT} parametric bootstrap refits per profile (`bootstrap_count_model`); p is derived "
      "from the fitted recoveries, p = 0.3 rG / rC.")
    w("- Not covered here: the dispersion of the grid profile (not used by the nested model) and a "
      "misspecified p (see `PROTOCOL_P_REPORT.md`). Stress truths are model parameters chosen to probe "
      "the rule outside the four 2013 combinations.")
    w()

    # ------------------------------------------------------------ section 0
    payload_bad = sum(agg[k].get("payload_bad", 0) for k in STUDY_KEYS if agg[k]["n"])
    crit["CH6"].cells = num.checked + sum(agg[k]["n"] for k in STUDY_KEYS)
    crit["CH6"].violations = len(num.violations) + payload_bad
    if crit["CH6"].violations:
        crit["CH6"].where = num.violations[0] if num.violations else "study payload"
    clist = list(crit.values())
    over = cm.overall([c for c in clist if c.kind != "info"])

    findings = []
    low_e0, low_any = [], []
    for key in STUDY_KEYS:
        a = agg[key]
        if not a["n"]:
            continue
        for ci, conf in enumerate(CONFS):
            for o, name in enumerate(OPTIONS):
                for li, lam in enumerate(LAMS):
                    v = float(a["mean"][ci, o, li])
                    cell = (f"{tl(key[0])}, arm {ARMS[key[1]]}, conf {cm.conf_label(conf)}, {name}, "
                            f"lam {lam}")
                    if name == "E0" and v < conf - 0.01:
                        low_e0.append((cell, v))
                    if v < conf - 0.02:
                        low_any.append((cell, v))
    for label, items in (("chain coverage of E0 below conf - 0.01", low_e0),
                         ("chain coverage of any option below conf - 0.02", low_any)):
        if not items:
            findings.append(f"- Cells with {label}: none.")
        else:
            shown = "; ".join(f"{c}: {v:.4f}" for c, v in items[:20])
            more = f" (and {len(items) - 20} more)" if len(items) > 20 else ""
            findings.append(f"- Cells with {label} ({len(items)}): {shown}{more}.")

    lines = ["# Validation of the sequential protocol intervals: the full chain with estimated profiles", ""]
    counts_txt = ", ".join(f"{tl(k[0])} {ARMS[k[1]]} {N_STUDIES[k]}" for k in STUDY_KEYS)
    lines.append(
        "Every study simulates the spiked validation study of Kochanowski et al. (2013) (8 levels x "
        "20 replicates) from true method parameters, fits the three profiles as the package fits its "
        "built-in profiles (point values and bootstrap percentile ranges), builds the protocol with "
        "the derived p and evaluates the intervals of field records at true EPG values exactly "
        f"(enumeration of all records with probability >= {EPS:g}) and by Monte Carlo. The current "
        "interval of `sequential_epg` (E0) is compared with other splits of alpha between sampling and "
        "parameter uncertainty, a plug-in interval and Wilks intervals, evaluated in the harness only. "
        f"SIM_SCALE {cm.SCALE:g}: studies per truth and arm {counts_txt}; {M} field samples per "
        f"(study, lam); {N_BOOT} bootstrap refits per profile and study. Generated by "
        "`validation/run_protocol_chain_validation.py`.")
    lines.append("")
    lines.append("## 0. Summary of criteria")
    lines.append("")
    lines.append(f"Overall: {over}")
    lines.append("")
    lines += cm.criteria_table(clist)
    lines.append("")
    lines.append(f"- I1: {verdict}.")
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
