"""Comparison of interval constructions for the sequential reading protocol
(mcmaster_epg.protocol) at equal or attained coverage. Writes
validation/PROTOCOL_INTERVALS_REPORT.md (or the file named by INTERVALS_OUT).

Run from the repository root:  python validation/run_protocol_interval_comparison.py

Methods, all evaluated exactly (all records with probability at least 1e-12
enumerated with scipy.stats, independently of the package): E, the
estimate-ordered exact interval of `sequential_epg`; W, the Wilks
profile-likelihood interval; LR, the likelihood-ratio ordered exact interval
(Feldman-Cousins ordering, on a grid of true EPG values); and calibrated
versions Ec, Wc and Lc whose single tuning constant (tail, cut-off or mass) is
found by bisection so that the worst-case coverage over the evaluation grid
just reaches 0.95. Without parameter ranges for the nominal protocol and the
point values of the four built-in combinations; with the built-in ranges for
the four combinations (envelope over the corners of the parameter
rectangle), with the truth at the point values and at four corners. A Monte
Carlo cross-check compares simulated and exact coverage.

Parallel layout: pool tasks are chunks of interval records of one method,
chunks of the grid of the LR intervals (merged in grid order) and single
corners of the LR intervals with ranges; the bisections run in lockstep, one
batch of pool tasks per iteration. All tasks are deterministic; the Monte
Carlo draws use SeedSequence([2031, protocol, lam index]) in the main
process. The pool returns the tasks in order (imap) and the main process
assembles them in that order, so the report is the same for any number of
processes. Processes: WORKERS, else SLURM_CPUS_PER_TASK, else the CPUs
available here (at most 8), else 2.

Environment variables: INTERVALS_FAST=1 selects a quick mode (protocols
A. suum / pig and nominal, coverage grid of 41 points, LR grid step 0.02, 10
bisection iterations, no calibrated LR); SIM_SCALE (default 1) multiplies the
Monte Carlo draws; WORKERS sets the number of processes; INTERVALS_OUT names
the report file.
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
from mcmaster_epg import sequential_epg  # noqa: E402
from mcmaster_epg import protocol as P  # noqa: E402

OUT = cm.report_path(HERE / "PROTOCOL_INTERVALS_REPORT.md", "INTERVALS_OUT")
SEED = 2031
FAST = os.environ.get("INTERVALS_FAST", "") == "1"
PROTOCOLS = (("nominal", None, "dog"),) + cm.COMBOS
PIDS = (0, 4) if FAST else (0, 1, 2, 3, 4)
RANGED = tuple(p for p in PIDS if p != 0)
CONFS = (0.90, 0.95, 0.975)
CONF = 0.95
ALPHA = 1.0 - CONF
LEVEL_R = 1 - ALPHA / 2          # rectangle level with ranges (conf 0.95)
LAM_REPORT = (2, 5, 10, 25, 50, 100, 200, 400, 800)
N_EVAL = 41 if FAST else 121
LAM_EVAL = tuple(sorted({round(float(x), 6) for x in np.geomspace(2, 800, N_EVAL)}
                        | {float(x) for x in LAM_REPORT}))
LAM_EVAL_R = tuple(sorted({round(float(x), 6) for x in np.geomspace(2, 800, 41)}
                          | {float(x) for x in LAM_REPORT}))
LR_STEP = 0.02 if FAST else 0.004
N_ITER = 10 if FAST else 20
LR_CHUNK = 200
EPS = 1e-12
LAM_MC = (10, 50, 200)
N_MC = cm.scaled(20000)
Z_MAX = 4.5
CHUNK_KNOWN = 32
CHUNK_RANGES = 4
N_I9 = 20
CAL_RANGE = {"Ec": (1e-4, 0.25), "Wc": (0.5, 40.0), "Lc": (0.80, 0.9999)}
# which end of the bracket is feasible: Ec smaller t, Wc and Lc larger constants
CAL_FEASIBLE_LOW = {"Ec": True, "Wc": False, "Lc": False}
TRUTH_NAMES = ("point",) + cm.CORNER_NAMES
METHODS = ("E", "W", "LR")


def pname(pid):
    return PROTOCOLS[pid][0]


_PROT = {}


def known_protocol(pid):
    key = ("known", pid)
    if key not in _PROT:
        _, sp, mx = PROTOCOLS[pid]
        _PROT[key] = cm.without_ranges(cm.builtin_protocol(sp, mx))
    return _PROT[key]


def ranged_protocol(pid):
    _, sp, mx = PROTOCOLS[pid]
    return cm.builtin_protocol(sp, mx)


def theta_known(pid):
    return P._point_theta(known_protocol(pid))


def truths_ranged(pid):
    prot = ranged_protocol(pid)
    return [P._point_theta(prot)] + cm.corner_truths(prot, LEVEL_R)


def nominal_param(method, ranged, conf):
    alpha = 1.0 - conf
    if method == "E":
        return alpha / 4 if ranged else alpha / 2
    if method == "W":
        return float(chi2.ppf(1 - alpha / 2, 1)) if ranged else float(chi2.ppf(conf, 1))
    return 1 - alpha / 2 if ranged else conf


# ---------------------------------------------------------------- pool tasks
def interval_task(method, ranged, pid, param, records):
    """Rows of a method for some records: E (est, lo, hi); W (est, lo, hi,
    guard, residual, own)."""
    prot = ranged_protocol(pid) if ranged else known_protocol(pid)
    level = LEVEL_R if ranged else None
    thetas = cm.protocol_thetas(prot, level)
    point = P._point_theta(prot)
    out = []
    for s, c in records:
        if method == "E":
            out.append(cm.interval_E_thetas(thetas, point, prot.factors, s, c, param))
        else:
            out.append(cm.interval_W_thetas(thetas, point, prot.factors, s, c, param))
    return out


def lr_grid_task(pid, i0, i1, targets):
    grid = cm.lr_grid(LR_STEP)
    return cm.lr_entry(theta_known(pid), targets, grid[i0:i1])


def lr_corner_task(pid, j, targets):
    prot = ranged_protocol(pid)
    theta = P._corner_thetas(prot, LEVEL_R)[j]
    grid = cm.lr_grid(LR_STEP)
    lo, hi, cens = cm.lr_from_entry(cm.lr_entry(theta, targets, grid), grid,
                                    nominal_param("LR", True, CONF), allow_absent=True)
    return lo, hi, cens


def lr_targets_known(pid):
    """Targets of the LR intervals without ranges: the records of the truth over
    LAM_EVAL and the standard records (sorted)."""
    return sorted(cm.record_set(theta_known(pid), LAM_EVAL, EPS) | set(cm.STANDARD))


def lr_targets_ranged(pid):
    """Targets of the LR intervals with ranges: the records of the point and the
    four corner truths over LAM_EVAL_R and the standard records (sorted)."""
    recs = set(cm.STANDARD)
    for theta in truths_ranged(pid):
        recs |= cm.record_set(theta, LAM_EVAL_R, EPS)
    return sorted(recs)


def lr_known_tables(entry, grid, targets):
    """LR tables without ranges: {conf: ({(stage, count): (lo, hi)}, set of
    censored records)}."""
    out = {}
    for conf in CONFS:
        lo, hi, cens = cm.lr_from_entry(entry, grid, conf)
        out[conf] = ({r: (a, b) for r, a, b in zip(targets, lo, hi)},
                     {r for r, c in zip(targets, cens) if c})
    return out


def lr_envelope(pid, corner_results, targets):
    """Envelope over the corners of the LR intervals with ranges (per-corner
    extended limits; minimum of the lower and maximum of the upper limits over
    the corners where the record is accepted), guarded by the point estimate.
    Returns the table {(stage, count): (est, lo, hi)} and the counts: empty
    (corner, record) pairs, guard activations, censored (corner, record) pairs,
    corners with a censored record, and the set of censored envelope records
    (censored at one corner at least)."""
    prot = ranged_protocol(pid)
    point = P._point_theta(prot)
    lo_all = np.array([r[0] for r in corner_results])
    hi_all = np.array([r[1] for r in corner_results])
    cens_all = np.array([r[2] for r in corner_results], dtype=bool)
    absent = np.isnan(lo_all)
    if np.any(absent.all(axis=0)):
        raise ValueError(f"{pname(pid)}: a target record is accepted at no corner")
    los = np.nanmin(lo_all, axis=0)
    his = np.nanmax(hi_all, axis=0)
    tab, guard = {}, 0
    for r, a, b in zip(targets, los, his):
        est = P._mle(r[0], r[1], point, prot.factors)
        guard += bool(a > est or b < est)
        tab[r] = (est, min(float(a), est), max(float(b), est))
    info = {"absent": int(absent.sum()), "guard": guard, "cens_pairs": int(cens_all.sum()),
            "cens_corners": int(cens_all.any(axis=1).sum()),
            "cens_records": {r for r, c in zip(targets, cens_all.any(axis=0)) if c}}
    return tab, info


def censored_mass(truths, lams, censored):
    """Largest over the truths and lam of the probability of the censored
    records (sum of their probabilities at that truth and lam)."""
    best = 0.0
    if not censored:
        return best
    for theta in truths:
        for lam in lams:
            st, ct, pr, _ = cm.enumerate_records(theta, lam, EPS)
            mass = sum(q for s_, c_, q in zip(st.tolist(), ct.tolist(), pr.tolist())
                       if (s_, c_) in censored)
            best = max(best, mass)
    return best


def i1_task(pid, ranged):
    prot = ranged_protocol(pid) if ranged else known_protocol(pid)
    out = []
    for conf in CONFS:
        alpha = 1.0 - conf
        for s, c in cm.STANDARD:
            if ranged:
                mine = cm.interval_E(prot, s, c, alpha / 4, 1 - alpha / 2)
            else:
                mine = cm.interval_E(prot, s, c, alpha / 2, None)
            r = sequential_epg(s, c, prot, conf)
            ref = (r.epg, r.ci_low, r.ci_high)
            rel = max(abs(a - b) / max(abs(a), abs(b)) if max(abs(a), abs(b)) > 0 else 0.0
                      for a, b in zip(mine, ref))
            out.append((f"{pname(pid)}, {'ranges' if ranged else 'no ranges'}, conf "
                        f"{cm.conf_label(conf)}, record ({s}, {c})", rel))
    return out


def i9_task(pid):
    grid = cm.lr_grid(LR_STEP)
    idx = np.linspace(0, grid.size - 1, N_I9).round().astype(int)
    out = []
    for i in idx:
        lam = float(grid[i])
        mass_acc, agree = cm.lr_check(theta_known(pid), lam, CONF)
        out.append((lam, mass_acc, agree))
    return out


def run_task(task):
    kind = task[0]
    if kind == "iv":
        return interval_task(*task[1:])
    if kind == "lrgrid":
        return lr_grid_task(*task[1:])
    if kind == "lrcorner":
        return lr_corner_task(*task[1:])
    if kind == "i1":
        return i1_task(*task[1:])
    return i9_task(*task[1:])


# ---------------------------------------------------------------- evaluation
def evaluate(table, truths, lams):
    """Exact coverage of an interval table: share, cov, wid (truth, lam, stage)
    and omitted mass (truth, lam)."""
    nt, nl = len(truths), len(lams)
    share = np.zeros((nt, nl, 4))
    cov = np.zeros((nt, nl, 4))
    wid = np.zeros((nt, nl, 4))
    om = np.zeros((nt, nl))
    for ti, theta in enumerate(truths):
        for li, lam in enumerate(lams):
            share[ti, li], cov[ti, li], wid[ti, li], om[ti, li] = cm.exact_cell(theta, lam, table, EPS)
    return {"share": share, "cov": cov, "wid": wid, "om": om, "marg": cov.sum(-1),
            "width": wid.sum(-1)}


def iv_tasks(method, ranged, pid, param, records):
    size = CHUNK_RANGES if ranged else CHUNK_KNOWN
    return [("iv", method, ranged, pid, param, records[j:j + size])
            for j in range(0, len(records), size)]


def collect(tasks, results):
    """{(method, ranged, pid, param): table} and the W diagnostics."""
    tables, wdiag = {}, []
    for task, rows in zip(tasks, results):
        if task[0] != "iv":
            continue
        _, method, ranged, pid, param, recs = task
        tab = tables.setdefault((method, ranged, pid, param), {})
        for rec, row in zip(recs, rows):
            tab[rec] = tuple(row[:3])          # (est, lo, hi); W diagnostics kept apart
            if method == "W":
                wdiag.append((f"{pname(pid)}, {'ranges' if ranged else 'no ranges'}, cut "
                              f"{param:.6g}, record {rec}", row[4], row[5], row[3]))
    return tables, wdiag


def main():
    start = time.perf_counter()

    def elapsed():
        return time.perf_counter() - start

    n_proc = cm.processes()
    print(f"{'fast mode, ' if FAST else ''}SIM_SCALE {cm.SCALE:g}; {len(LAM_EVAL)} lam without "
          f"ranges, {len(LAM_EVAL_R)} with ranges; LR step {LR_STEP:g}; {n_proc} processes", flush=True)

    # ------------------------------------------------------------ records and draws (main)
    mc = {}
    for pid in PIDS:
        for lid, lam in enumerate(LAM_MC):
            rng = np.random.default_rng(np.random.SeedSequence([SEED, pid, lid]))
            mc[(pid, lam)] = cm.draw_field(rng, theta_known(pid), lam, N_MC)
    rec_k, rec_kw, rec_r = {}, {}, {}
    for pid in PIDS:
        rec_k[pid] = lr_targets_known(pid)
        recs = set(rec_k[pid])
        for lam in LAM_MC:
            st, ct = mc[(pid, lam)]
            recs |= set(zip(st.tolist(), ct.tolist()))
        rec_kw[pid] = sorted(recs)
    for pid in RANGED:
        rec_r[pid] = lr_targets_ranged(pid)
    grid = cm.lr_grid(LR_STEP)
    n_corner = {pid: len(P._corner_thetas(ranged_protocol(pid), LEVEL_R)) for pid in RANGED}
    print(f"records: {sum(len(v) for v in rec_kw.values())} without ranges, "
          f"{sum(len(v) for v in rec_r.values())} with ranges; LR grid {grid.size} points; after "
          f"{elapsed():.0f} s", flush=True)

    # ------------------------------------------------------------ phase 1
    tasks = []
    for pid in RANGED:
        for j in range(n_corner[pid]):
            tasks.append(("lrcorner", pid, j, rec_r[pid]))
    for pid in RANGED:
        for method in ("E", "W"):
            tasks += iv_tasks(method, True, pid, nominal_param(method, True, CONF), rec_r[pid])
    for pid in PIDS:
        for i0 in range(0, grid.size, LR_CHUNK):
            tasks.append(("lrgrid", pid, i0, min(i0 + LR_CHUNK, grid.size), rec_k[pid]))
    for pid in PIDS:
        tasks.append(("i1", pid, False))
        if pid in RANGED:
            tasks.append(("i1", pid, True))
    tasks.append(("i9", PIDS[0]))
    for pid in PIDS:
        for conf in CONFS:
            for method in ("E", "W"):
                tasks += iv_tasks(method, False, pid, nominal_param(method, False, conf), rec_kw[pid])
    print(f"phase 1: {len(tasks)} tasks after {elapsed():.0f} s", flush=True)
    pool = Pool(n_proc)
    try:
        res1 = list(pool.imap(run_task, tasks, chunksize=1))
        print(f"phase 1 done after {elapsed():.0f} s", flush=True)
        tables, wdiag = collect(tasks, res1)
        entry, lr_corner, i1_rows, i9_rows = {}, {}, [], []
        for task, r in zip(tasks, res1):
            if task[0] == "lrgrid":
                entry.setdefault(task[1], []).append(r)
            elif task[0] == "lrcorner":
                lr_corner[(task[1], task[2])] = r
            elif task[0] == "i1":
                i1_rows += r
            elif task[0] == "i9":
                i9_rows = r
        entry = {pid: np.vstack(parts) for pid, parts in entry.items()}

        # LR tables
        lr_tab, lr_cens_k = {}, {}
        for pid in PIDS:
            for conf, (tab, cens) in lr_known_tables(entry[pid], grid, rec_k[pid]).items():
                lr_tab[(pid, conf)] = tab
                lr_cens_k[(pid, conf)] = cens
        lr_tab_r, lr_info = {}, {}
        for pid in RANGED:
            lr_tab_r[pid], lr_info[pid] = lr_envelope(
                pid, [lr_corner[(pid, j)] for j in range(n_corner[pid])], rec_r[pid])
        lr_guard = sum(v["guard"] for v in lr_info.values())
        lr_absent = sum(v["absent"] for v in lr_info.values())

        # -------------------------------------------------------- nominal-level evaluation
        res = {}
        for pid in PIDS:
            truths = [theta_known(pid)]
            for conf in CONFS:
                for method in METHODS:
                    if method == "LR":
                        tab = lr_tab[(pid, conf)]
                    else:
                        tab = tables[(method, False, pid, nominal_param(method, False, conf))]
                    res[(pid, False, method, conf)] = evaluate(tab, truths, LAM_EVAL)
        for pid in RANGED:
            truths = truths_ranged(pid)
            for method in METHODS:
                tab = lr_tab_r[pid] if method == "LR" else \
                    tables[(method, True, pid, nominal_param(method, True, CONF))]
                res[(pid, True, method, CONF)] = evaluate(tab, truths, LAM_EVAL_R)
        print(f"nominal-level coverage done after {elapsed():.0f} s", flush=True)

        # -------------------------------------------------------- calibrations (lockstep)
        cals = []
        for pid in PIDS:
            for name in ("Ec", "Wc") + (() if FAST else ("Lc",)):
                cals.append({"name": name, "pid": pid, "ranged": False})
        for pid in RANGED:
            for name in ("Ec", "Wc"):
                cals.append({"name": name, "pid": pid, "ranged": True})
        for c in cals:
            c["lo"], c["hi"] = CAL_RANGE[c["name"]]
            c["evals"] = {}

        def run_evals(requests):
            """requests: list of (cal, param); evaluates them (pool for E and W,
            main process for LR) and stores the results in cal["evals"]."""
            batch = []
            for c, param in requests:
                if c["name"] == "Lc":
                    continue
                method = c["name"][0]
                recs = rec_r[c["pid"]] if c["ranged"] else rec_kw[c["pid"]]
                batch += iv_tasks(method, c["ranged"], c["pid"], param, recs)
            out = list(pool.imap(run_task, batch, chunksize=1)) if batch else []
            tabs, wd = collect(batch, out)
            wdiag.extend(wd)
            for c, param in requests:
                if c["name"] == "Lc":
                    lo, hi, _ = cm.lr_from_entry(entry[c["pid"]], grid, param)
                    tab = {r: (a, b) for r, a, b in zip(rec_k[c["pid"]], lo, hi)}
                else:
                    tab = tabs[(c["name"][0], c["ranged"], c["pid"], param)]
                if c["ranged"]:
                    ev = evaluate(tab, truths_ranged(c["pid"]), LAM_EVAL_R)
                else:
                    ev = evaluate(tab, [theta_known(c["pid"])], LAM_EVAL)
                ev["worst"] = float((ev["marg"] + ev["om"]).min())
                ev["feasible"] = ev["worst"] >= CONF
                c["evals"][param] = ev

        # the invariant holds for the ends of the brackets by assumption (they
        # are not evaluated); only midpoints are evaluated
        for it in range(N_ITER):
            reqs = [(c, (c["lo"] + c["hi"]) / 2) for c in cals]
            run_evals(reqs)
            for c, mid in reqs:
                feasible = c["evals"][mid]["feasible"]
                if CAL_FEASIBLE_LOW[c["name"]]:
                    if feasible:
                        c["lo"] = mid
                    else:
                        c["hi"] = mid
                elif feasible:
                    c["hi"] = mid
                else:
                    c["lo"] = mid
            print(f"bisection iteration {it + 1}/{N_ITER} done after {elapsed():.0f} s", flush=True)
        for c in cals:
            c["const"] = c["lo"] if CAL_FEASIBLE_LOW[c["name"]] else c["hi"]
            c["moved"] = c["const"] in c["evals"]
        # a feasible end that never moved has not been evaluated yet
        run_evals([(c, c["const"]) for c in cals if not c["moved"]])
        for c in cals:
            c["ev"] = c["evals"][c["const"]]
            a, b = CAL_RANGE[c["name"]]
            c["rel_len"] = (c["hi"] - c["lo"]) / (b - a)
    finally:
        pool.close()
        pool.join()
    print(f"calibrations done after {elapsed():.0f} s", flush=True)
    cal_of = {(c["name"], c["pid"], c["ranged"]): c for c in cals}

    # ------------------------------------------------------------ Monte Carlo
    mc_rows = []
    for pid in PIDS:
        for lam in LAM_MC:
            st, ct = mc[(pid, lam)]
            li = LAM_EVAL.index(float(lam))
            for method in ("E", "W"):
                tab = tables[(method, False, pid, nominal_param(method, False, CONF))]
                hits = sum(tab[(s, c)][1] <= lam <= tab[(s, c)][2]
                           for s, c in zip(st.tolist(), ct.tolist()))
                sim = hits / st.size
                exact = float(res[(pid, False, method, CONF)]["marg"][0, li])
                z = (sim - exact) / cm.se(exact, st.size)
                mc_rows.append((pid, lam, method, sim, exact, z))

    # ------------------------------------------------------------ summaries
    def lowest_cond(ev, floor, ti=0):
        best = None
        lams = LAM_EVAL if ev["share"].shape[1] == len(LAM_EVAL) else LAM_EVAL_R
        for li, lam in enumerate(lams):
            for st in range(4):
                sh = ev["share"][ti, li, st]
                if sh >= floor:
                    v = ev["cov"][ti, li, st] / sh
                    if best is None or v < best[0]:
                        best = (v, lam, st)
        return best

    def gm_ratio(ev, ref, ti=0):
        return float(np.exp(np.mean(np.log(ev["width"][ti] / ref["width"][ti]))))

    # ------------------------------------------------------------ criteria
    crit = {
        "I1": cm.Criterion("I1", "`interval_E` equals `sequential_epg`, 12 standard records, conf 0.90, "
                           "0.95, 0.975, protocols without and with ranges, relative difference <= 1e-9"),
        "I2": cm.Criterion("I2", "Method E without ranges: exact coverage + omitted mass >= conf - 1e-9 "
                           "over the evaluation grid, every protocol and conf"),
        "I3": cm.Criterion("I3", "Method E with ranges at the corner truths: coverage + omitted mass "
                           ">= (1 + conf)/2 - 1e-9"),
        "I4": cm.Criterion("I4", "Method LR without ranges (extended limits), conf 0.90, 0.95, 0.975: "
                           "exact coverage + omitted mass over the evaluation grid >= conf - 0.002"),
        "I5": cm.Criterion("I5", "Calibrated Ec, Wc, Lc (without ranges) and Ec, Wc (with ranges): "
                           "attained minimum coverage + omitted mass >= 0.95 - 1e-9; bisection "
                           "interval at exit shorter than 1e-3 of the constant range"),
        "I6": cm.Criterion("I6", "Wilks: abs(2 (loglik(est) - loglik(limit)) - cut) <= 1e-6 at every "
                           "computed limit, and every W interval contains the MLE of its own theta",
                           "count"),
        "I7": cm.Criterion("I7", f"Monte Carlo against exact, methods E and W, conf 0.95, protocols "
                           f"without ranges x lam {LAM_MC}, abs z <= {Z_MAX:g}"),
        "I8": cm.Criterion("I8", "Every table value finite", "count"),
        "I9": cm.Criterion("I9", f"LR mass rule: at {N_I9} grid points of the first protocol the accepted "
                           "records have cumulative probability >= mass - 1e-12 (and the entry-mass "
                           "representation gives the same set)", "count"),
    }
    for where, rel in i1_rows:
        crit["I1"].margin(cm.REL - rel, where)
    for pid in PIDS:
        for conf in CONFS:
            ev = res[(pid, False, "E", conf)]
            co = ev["marg"][0] + ev["om"][0]
            li = int(np.argmin(co))
            for lj in range(len(LAM_EVAL)):
                crit["I2"].margin(co[lj] - (conf - 1e-9),
                                  f"{pname(pid)}, conf {cm.conf_label(conf)}, lam {LAM_EVAL[lj]:g}")
            ev = res[(pid, False, "LR", conf)]
            co = ev["marg"][0] + ev["om"][0]
            for lj in range(len(LAM_EVAL)):
                crit["I4"].margin(co[lj] - (conf - 0.002),
                                  f"{pname(pid)}, conf {cm.conf_label(conf)}, lam {LAM_EVAL[lj]:g}")
            del li
    for pid in RANGED:
        ev = res[(pid, True, "E", CONF)]
        for ti in range(1, 5):
            co = ev["marg"][ti] + ev["om"][ti]
            for lj in range(len(LAM_EVAL_R)):
                crit["I3"].margin(co[lj] - ((1 + CONF) / 2 - 1e-9),
                                  f"{pname(pid)}, {TRUTH_NAMES[ti]}, lam {LAM_EVAL_R[lj]:g}")
    for c in cals:
        where = f"{c['name']}, {pname(c['pid'])}{', ranges' if c['ranged'] else ''}"
        crit["I5"].margin(c["ev"]["worst"] - (CONF - 1e-9), where + " (coverage)")
        crit["I5"].margin(1e-3 - c["rel_len"], where + " (bisection length)")
    for where, resid, own, _ in wdiag:
        crit["I6"].count(not (resid <= 1e-6 and own), where)
    for pid, lam, method, sim, exact, z in mc_rows:
        crit["I7"].margin(Z_MAX - abs(z), f"{pname(pid)}, lam {lam}, {method}")
    for lam, mass_acc, agree in i9_rows:
        crit["I9"].count(not (mass_acc >= CONF - 1e-12 and agree), f"{pname(PIDS[0])}, lam {lam:.6g}")
    w_guard = sum(1 for _, _, _, g in wdiag if g)

    # ------------------------------------------------------------ report body
    num = cm.Numbers()
    body = []

    def w(text=""):
        body.append(text)

    def cond_text(best):
        if best is None:
            return "-"
        return f"{num.fix(best[0])} (lam {best[1]:g}, {cm.stage_label(best[2])})"

    def widths_at(ev, lams_grid, ti=0):
        return [num.fix(ev["width"][ti, lams_grid.index(float(lam))], 1) for lam in (10, 25, 100, 400)]

    w("## 1. Known parameters: coverage and width at nominal level 0.95")
    w()
    w(f"Exact coverage over the evaluation grid ({len(LAM_EVAL)} lam from 2 to 800); lam below conf: "
      "number of grid values with coverage + omitted mass < conf; conditional coverage: coverage among "
      "the records of a stage whose share is at least the floor; width ratio: geometric mean over the "
      "grid of mean width / mean width of E.")
    w()
    w("| Protocol | Method | Min coverage | at lam | Mean coverage | lam below conf | Lowest conditional (share >= 0.20) | Lowest conditional (share >= 0.10) | Geometric mean width ratio to E |")
    w("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    low_w = []
    for pid in PIDS:
        ref = res[(pid, False, "E", CONF)]
        for method in METHODS:
            ev = res[(pid, False, method, CONF)]
            marg = ev["marg"][0]
            li = int(np.argmin(marg))
            below = int(np.sum(marg + ev["om"][0] < CONF))
            w(f"| {pname(pid)} | {method} | {num.fix(marg[li])} | {LAM_EVAL[li]:g} | {num.fix(marg.mean())} | "
              f"{below} | {cond_text(lowest_cond(ev, 0.20))} | {cond_text(lowest_cond(ev, 0.10))} | "
              f"{num.fix(gm_ratio(ev, ref), 3)} |")
    w()
    w("Width ratio to E (mean width of the method / mean width of E, conf 0.95) at the report lam:")
    w()
    w("| Protocol | Method | " + " | ".join(f"lam {lam}" for lam in LAM_REPORT) + " |")
    w("|---|---|" + "---:|" * len(LAM_REPORT))
    for pid in PIDS:
        ref = res[(pid, False, "E", CONF)]
        for method in ("W", "LR"):
            ev = res[(pid, False, method, CONF)]
            cells = []
            for lam in LAM_REPORT:
                li = LAM_EVAL.index(float(lam))
                cells.append(num.fix(ev["width"][0, li] / ref["width"][0, li], 3))
            w(f"| {pname(pid)} | {method} | {' | '.join(cells)} |")
    w()
    for pid in PIDS:
        for conf in CONFS:
            marg = res[(pid, False, "W", conf)]["marg"][0]
            for li, lam in enumerate(LAM_EVAL):
                if marg[li] < conf - 0.02:
                    low_w.append((f"{pname(pid)}, conf {cm.conf_label(conf)}, lam {lam:g}", float(marg[li])))

    w("## 2. Known parameters: coverage by stage at 0.95")
    w()
    w("Exact conditional coverage (coverage among the records of the stage) at the report lam; \"-\" "
      "when the share is below 1e-6.")
    w()
    w("| Protocol | lam | Stage | Share | E | W | LR |")
    w("|---|---:|---|---:|---:|---:|---:|")
    for pid in PIDS:
        for lam in LAM_REPORT:
            li = LAM_EVAL.index(float(lam))
            sh = res[(pid, False, "E", CONF)]["share"][0, li]
            for st in (1, 2, 3, 0):
                cells = []
                for method in METHODS:
                    ev = res[(pid, False, method, CONF)]
                    cells.append("-" if sh[st] < 1e-6 else num.fix(ev["cov"][0, li, st] / sh[st]))
                w(f"| {pname(pid)} | {lam} | {cm.stage_label(st)} | {num.fix(sh[st])} | {' | '.join(cells)} |")
    w()

    w("## 3. Known parameters: width at equal worst-case coverage")
    w()
    w("Calibrated variants: one tuning constant chosen by bisection so that the minimum over the "
      "evaluation grid of the exact coverage + omitted mass is >= 0.95 (Ec: the largest per-tail level "
      "t; Wc: the smallest cut-off; Lc: the smallest mass). Nominal E, W and LR as reference (tuning "
      "constant: tail 0.025, cut-off chi2(0.95, 1), mass 0.95). Widths are mean widths at the lam.")
    w()
    w("| Protocol | Method | Tuning constant | Min coverage | Mean coverage | Width at lam 10 | 25 | 100 | 400 | Geometric mean width ratio to nominal E |")
    w("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    ratios_cal = []
    for pid in PIDS:
        ref = res[(pid, False, "E", CONF)]
        rows = [(m, nominal_param(m, False, CONF), res[(pid, False, m, CONF)]) for m in METHODS]
        for name in ("Ec", "Wc", "Lc"):
            c = cal_of.get((name, pid, False))
            rows.append((name, None if c is None else c["const"], None if c is None else c["ev"]))
        for m, const, ev in rows:
            if ev is None:
                w(f"| {pname(pid)} | {m} | not computed in the fast mode | - | - | - | - | - | - | - |")
                continue
            marg = ev["marg"][0]
            ratio = gm_ratio(ev, ref)
            if m in ("Ec", "Wc", "Lc"):
                ratios_cal.append((f"{pname(pid)}, {m}", ratio))
            w(f"| {pname(pid)} | {m} | {num.sig(const, 6)} | {num.fix(marg.min())} | {num.fix(marg.mean())} | "
              f"{' | '.join(widths_at(ev, LAM_EVAL))} | {num.fix(ratio, 3)} |")
    w()

    w("## 4. Known parameters: levels 0.90 and 0.975")
    for conf in (0.90, 0.975):
        w()
        w(f"### Confidence {cm.conf_label(conf)}")
        w()
        w("| Protocol | Method | Min coverage | Mean coverage | Geometric mean width ratio to E |")
        w("|---|---|---:|---:|---:|")
        for pid in PIDS:
            ref = res[(pid, False, "E", conf)]
            for method in METHODS:
                ev = res[(pid, False, method, conf)]
                marg = ev["marg"][0]
                w(f"| {pname(pid)} | {method} | {num.fix(marg.min())} | {num.fix(marg.mean())} | "
                  f"{num.fix(gm_ratio(ev, ref), 3)} |")
    w()

    w("## 5. Parameter ranges: coverage at the point values and at the corners")
    w()
    w(f"Built-in profiles with ranges, conf 0.95: E (tail alpha/4, rectangle level 0.975), W (cut-off "
      f"chi2(0.975, 1), envelope over the corners at 0.975), LR (mass 0.975 per corner, envelope), and "
      f"the calibrated Ec and Wc (rectangle level 0.975, tuned over the point and the four corner "
      f"truths). Truths: the point values and the corners K1 to K4 at level 0.975; lowest exact "
      f"coverage over {len(LAM_EVAL_R)} lam from 2 to 800. The bound (1 + conf)/2 applies at the corners.")
    w()
    w("| Protocol | Method | Truth | Min coverage | at lam | Bound (1 + conf)/2 |")
    w("|---|---|---|---:|---:|---:|")
    low_lr = []
    for pid in RANGED:
        for m in ("E", "W", "LR", "Ec", "Wc"):
            ev = res[(pid, True, m, CONF)] if m in METHODS else cal_of[(m, pid, True)]["ev"]
            for ti, tname in enumerate(TRUTH_NAMES):
                marg = ev["marg"][ti]
                li = int(np.argmin(marg))
                bound = "-" if ti == 0 else num.fix((1 + CONF) / 2)
                w(f"| {pname(pid)} | {m} | {tname} | {num.fix(marg[li])} | {LAM_EVAL_R[li]:g} | {bound} |")
        marg = res[(pid, True, "LR", CONF)]["marg"][0]
        for li, lam in enumerate(LAM_EVAL_R):
            if marg[li] < CONF:
                low_lr.append((f"{pname(pid)}, lam {lam:g}", float(marg[li])))
    w()
    for pid in RANGED:
        ref = res[(pid, True, "E", CONF)]
        for name in ("Ec", "Wc"):
            c = cal_of[(name, pid, True)]
            ratio = gm_ratio(c["ev"], ref)
            ratios_cal.append((f"{pname(pid)} with ranges, {name}", ratio))
            w(f"- {pname(pid)}, {name}: tuning constant {num.sig(c['const'], 6)}, lowest coverage + "
              f"omitted mass over the five truths {num.fix(c['ev']['worst'])}, geometric mean width "
              f"ratio to E at the point truth {num.fix(ratio, 3)}.")
    w()

    w("## 6. Parameter ranges: coverage by stage and width")
    w()
    w("Truth at the point values, conf 0.95: conditional coverage and conditional mean width (mean "
      "width among the records of the stage) at the report lam; \"-\" when the share is below 1e-6.")
    for pid in RANGED:
        w()
        w(f"### {pname(pid)}")
        w()
        w("| Protocol | lam | Stage | Share | E | W | LR | Width E | Width W | Width LR |")
        w("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|")
        for lam in LAM_REPORT:
            li = LAM_EVAL_R.index(float(lam))
            sh = res[(pid, True, "E", CONF)]["share"][0, li]
            for st in (1, 2, 3, 0):
                covs, wids = [], []
                for method in METHODS:
                    ev = res[(pid, True, method, CONF)]
                    if sh[st] < 1e-6:
                        covs.append("-")
                        wids.append("-")
                    else:
                        covs.append(num.fix(ev["cov"][0, li, st] / sh[st]))
                        wids.append(num.fix(ev["wid"][0, li, st] / sh[st], 1))
                w(f"| {pname(pid)} | {lam} | {cm.stage_label(st)} | {num.fix(sh[st])} | "
                  f"{' | '.join(covs)} | {' | '.join(wids)} |")
    w()

    w("## 7. Limits for standard records")
    w()
    w("Conf 0.95. Without ranges: point parameters; with ranges: the built-in ranges (E tail 0.0125, W "
      "cut-off chi2(0.975, 1), LR mass 0.975 per corner, envelopes over the corners at level 0.975).")
    w()
    w("| Protocol | Parameters | Record | Estimate | E lower | E upper | W lower | W upper | LR lower | LR upper |")
    w("|---|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for ranged in (False, True):
        for pid in (RANGED if ranged else PIDS):
            te = tables[("E", ranged, pid, nominal_param("E", ranged, CONF))]
            tw = tables[("W", ranged, pid, nominal_param("W", ranged, CONF))]
            tl = lr_tab_r[pid] if ranged else lr_tab[(pid, CONF)]
            for rec in cm.STANDARD:
                e, wv, lv = te[rec], tw[rec], tl[rec]
                rtxt = "negative" if rec[0] == 0 else f"({rec[0]}, {rec[1]})"
                w(f"| {pname(pid)} | {'ranges' if ranged else 'known'} | {rtxt} | {num.sig(e[0])} | "
                  f"{num.sig(e[1])} | {num.sig(e[2])} | {num.sig(wv[1])} | {num.sig(wv[2])} | "
                  f"{num.sig(lv[-2])} | {num.sig(lv[-1])} |")
    w()

    max_om = max(float(ev["om"].max()) for ev in res.values())
    w("## 8. Notes")
    w()
    w("- W (Wilks): for each parameter set the limits solve 2 (loglik(MLE) - loglik(lam)) = cut on "
      "log lam (brentq, brackets MLE x exp(-12) and MLE x exp(12)); the negative record has lower limit "
      "0 and the upper limit solving 2 (loglik(1e-12) - loglik(lam)) = cut (no boundary correction). "
      "With ranges the envelope over the corners is taken and enlarged to the point estimate if needed "
      f"(guard activations: W {w_guard}, LR {lr_guard}).")
    w(f"- LR: at every grid value lam the records with probability >= {EPS:g} are ordered by "
      "R = P_lam(r) / P_est(r) (est(r) the MLE of the record; ties by stage, then count) and the "
      "shortest prefix whose cumulative probability reaches the mass is accepted. Grid: "
      f"exp(arange(log {cm.LR_LO:g}, log {cm.LR_HI:g}, {LR_STEP:g})), {grid.size} points. The LR limits are points of "
      f"this log grid with step {LR_STEP:g}: the hull of the accepted grid points extended by one grid "
      "point on each side (lower limit 0 when the record is accepted at the first grid point), so that "
      "every record accepted at one of the two grid points around a true lam covers it; the LR intervals "
      "are therefore slightly conservative between grid points, and about 0.4 % wider than the plain "
      "hull at step 0.004 (about 2.5 % at step 0.02). "
      "With ranges the extension is applied at each corner before the envelope; the records of all "
      "five truths are the targets at every corner, and a record whose "
      f"probability is below {EPS:g} at every grid value under a corner's parameters is never accepted "
      "there and contributes no limits from that corner (an enumerated record that is never accepted "
      f"would be an error); such (corner, record) pairs: {lr_absent} ("
      + ", ".join(f"{pname(pid)} {lr_info[pid]['absent']}" for pid in RANGED) + ").")
    w(f"- Censored LR limits (information): a record accepted at the last grid point ({grid[-1]:.6g}) "
      "has an acceptance region reaching or passing the grid end; its upper limit is the last grid "
      "point, it enters the envelope, the guard, the coverage (not affected: every evaluated lam is far "
      "below the grid end) and the width (a lower bound for such a record) like any other limit. "
      "Without ranges, censored records at conf 0.90 / 0.95 / 0.975 and the largest censored "
      "probability over the evaluation grid: "
      + "; ".join(f"{pname(pid)} " + " / ".join(str(len(lr_cens_k[(pid, conf)])) for conf in CONFS)
                  + ", mass " + num.sig(max(censored_mass([theta_known(pid)], LAM_EVAL,
                                                          lr_cens_k[(pid, conf)]) for conf in CONFS), 3)
                  for pid in PIDS) + ".")
    if RANGED:
        w("- Censored LR limits with ranges, per protocol: (a) censored (corner, record) pairs, (b) "
          "censored records of the envelope (censored at one corner at least), (c) the largest censored "
          "probability over the five truths and the evaluation grid: "
          + "; ".join(f"{pname(pid)} (a) {lr_info[pid]['cens_pairs']} in {lr_info[pid]['cens_corners']} "
                      f"corners, (b) {len(lr_info[pid]['cens_records'])}, (c) "
                      + num.sig(censored_mass(truths_ranged(pid), LAM_EVAL_R,
                                              lr_info[pid]['cens_records']), 3)
                      for pid in RANGED) + ".")
    w("- Tuning: Ec, Wc and Lc have one constant each, found by bisection on the brackets Ec t in "
      "[1e-4, 0.25], Wc cut in [0.5, 40], Lc mass in [0.80, 0.9999] (invariant: the end on the feasible "
      "side feasible, the other not; the ends are not evaluated, only the midpoints; "
      f"{N_ITER} iterations; the constant is the last feasible end); \"equal worst-case coverage\" means that each calibrated "
      "method just reaches a minimum exact coverage of 0.95 over the evaluation grid (with ranges also "
      "over the point and the four corner truths), so their widths are compared at the same worst case.")
    for c in cals:
        if not c["moved"]:
            state = "feasible" if c["ev"]["feasible"] else "not feasible (check I5 fails)"
            w(f"- {c['name']}, {pname(c['pid'])}{', ranges' if c['ranged'] else ''}: the feasible end of "
              f"the bracket never moved; evaluated at exit: {state}.")
    w(f"- Evaluation grid without ranges: {len(LAM_EVAL)} values (geomspace(2, 800, {N_EVAL}) rounded to 6 "
      f"decimals, with the report lam); with ranges {len(LAM_EVAL_R)} values (geomspace(2, 800, 41) with "
      "the report lam).")
    w(f"- Exact coverage: records with probability >= {EPS:g} (scipy.stats pmfs, independent of the "
      f"package); the true value lies in [value, value + omitted mass]; largest omitted mass {max_om:.3g}.")
    w(f"- Monte Carlo: {N_MC} records per (protocol, lam) from SeedSequence([{SEED}, protocol, lam "
      f"index]) (protocols 0 nominal to 4 A. suum / pig, lam index in {LAM_MC}); z = (simulated - "
      "exact) / SE(exact, n), SE(c, n) = sqrt(max(c (1 - c), 1/n) / n). Largest abs z: "
      f"{max(abs(r[5]) for r in mc_rows):.2f}.")
    if FAST:
        w("- Fast mode: protocols nominal and A. suum / pig, coarse grids, 10 bisection iterations, no Lc.")
    w(f"- SIM_SCALE {cm.SCALE:g} (only the Monte Carlo cross-check scales).")
    w()

    crit["I8"].cells = num.checked
    crit["I8"].violations = len(num.violations)
    if num.violations:
        crit["I8"].where = num.violations[0]
    clist = list(crit.values())
    over = cm.overall(clist)
    findings = []
    for label, items in (("Wilks coverage below conf - 0.02 (without ranges)", low_w),
                         ("LR with ranges below conf at the point truth", low_lr)):
        if items:
            shown = "; ".join(f"{c}: {v:.4f}" for c, v in items[:20])
            more = f" (and {len(items) - 20} more)" if len(items) > 20 else ""
            findings.append(f"- Cells with {label} ({len(items)}): {shown}{more}.")
        else:
            findings.append(f"- Cells with {label}: none.")
    findings.append("- Geometric mean width ratio of the calibrated variants to nominal E: "
                    + "; ".join(f"{c}: {v:.3f}" for c, v in ratios_cal) + ".")
    lines = ["# Interval constructions for the sequential protocol: width at equal or attained coverage", ""]
    lines.append(
        "Methods: E, the estimate-ordered exact interval of `sequential_epg`; W, the Wilks "
        "profile-likelihood interval; LR, the likelihood-ratio ordered exact interval; and the "
        "calibrated variants Ec, Wc and Lc (one tuning constant each, chosen so that the worst-case "
        "exact coverage just reaches 0.95). All coverages are exact (enumeration of every record with "
        f"probability >= {EPS:g}), with a Monte Carlo cross-check; known parameters for the nominal "
        "protocol and the point values of the built-in combinations, and the built-in parameter "
        f"ranges. {'Fast mode. ' if FAST else ''}SIM_SCALE {cm.SCALE:g} ({N_MC} Monte Carlo records per "
        "cell). Generated by `validation/run_protocol_interval_comparison.py`.")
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
