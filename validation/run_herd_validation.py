"""Simulation check of the herd-level results (mcmaster_epg.herd).
Writes validation/HERD_REPORT.md.

Run from the repository root:  python validation/run_herd_validation.py

Herds are simulated from a known distribution of true EPG among animals.
Counts are drawn from the count model, with a new (recovery, k) for every
herd taken from a fresh parametric bootstrap of the spiking design: the
uncertainty the intervals are built to include.

Parallel layout: every row of the report has its own random generator, used
only to simulate its herds. The main process simulates the herds of each row
with it, in the order of a serial loop, and a pool of processes estimates
them in chunks of fixed size, put back in the original order. The only
random numbers drawn in estimation are the bootstrap herds of the calibrated
aggregation model, from a seed fixed by the row and the position of the herd.
The report is therefore the same for any number of processes. Processes: SLURM_CPUS_PER_TASK, else the
CPUs available here (at most 8), else 2.
"""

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
from scipy.stats import gamma  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mcmaster_epg import validation_data as vd  # noqa: E402
from mcmaster_epg.counts import bootstrap_count_model, fitted_counts  # noqa: E402
from mcmaster_epg.herd import (_lp_limits, _tail_matrix, aggregated_estimates,  # noqa: E402
                               animals_needed, count_model, events, fraction_above,
                               herd_mean)

OUT = Path(__file__).resolve().parent / "HERD_REPORT.md"
SEED = 2026
CONF = 0.95
# SIM_SCALE (environment variable, default 1) multiplies the numbers of
# simulated herds, e.g. SIM_SCALE=4 on a cluster node, or 0.05 for a quick
# smoke run (every number at least 1)
SCALE = float(os.environ.get("SIM_SCALE", 1))


def scaled(base):
    return max(1, round(base * SCALE))


N_FREE = scaled(300)      # herds per row, assumption-free limits and mean
N_AGG = {30: scaled(200), 100: scaled(100)}   # herds per row, aggregation model (slower)
N_PLAN = scaled(10000)    # herds per row, planning
# bootstrap herds of the calibrated aggregation model (HERD_N_BOOT for quick runs)
N_BOOT = int(os.environ.get("HERD_N_BOOT", 200))
# herds per pool task (fixed, so that results do not depend on the pool):
# about 5 s of work for the assumption-free rows, 40 s for the aggregation model
CHUNK_FREE = 25
CHUNK_AGG = 10
THRESHOLDS = (50, 150)
COMBOS = [("toxocara_canis", "dog", "whole_chamber"),
          ("ascaris_suum", "pig", "whole_chamber"),
          ("trichuris", "dog", "one_grid")]
AGG_COMBOS = COMBOS[:2]
NAMES = {"toxocara_canis": "Toxocara canis", "trichuris": "Trichuris",
         "ascaris_suum": "Ascaris suum"}


def name(key):
    return f"{NAMES[key[0]]}, {key[1]}, {key[2].replace('_', ' ')}"


def processes():
    """Worker processes: the CPUs of the Slurm job, else the CPUs available
    here (at most 8, so that a laptop or login node stays usable), else 2."""
    if os.environ.get("SLURM_CPUS_PER_TASK"):
        return max(1, int(os.environ["SLURM_CPUS_PER_TASK"]))
    try:
        n = len(os.sched_getaffinity(0))
    except AttributeError:          # not available on Windows and macOS
        n = os.cpu_count()
    return min(n, 8) if n else 2


# Herds: (label, gamma model holds?, parameters)
HERDS = [
    ("aggregated: 50% free, gamma shape 0.5, mean 200", True, ("gamma", 0.5, 0.5, 200)),
    ("moderate: 20% free, gamma shape 2, mean 80", True, ("gamma", 0.2, 2.0, 80)),
    ("two groups: 70% free, 30% at 150 EPG", False, ("points", [0, 150], [0.7, 0.3])),
    ("bimodal: 30% free, 50% at 45 EPG, 20% at 3000", False,
     ("points", [0, 45, 3000], [0.3, 0.5, 0.2])),
]


def draw(spec, rng, n):
    if spec[0] == "gamma":
        _, p_free, shape, mean = spec
        lam = rng.gamma(shape, mean / shape, n)
        return np.where(rng.random(n) < p_free, 0.0, lam)
    return rng.choice(np.asarray(spec[1], float), size=n, p=spec[2])


def truth_above(spec, t):
    if spec[0] == "gamma":
        _, p_free, shape, mean = spec
        return (1 - p_free) * gamma.sf(t, shape, scale=mean / shape)
    pts, pr = np.asarray(spec[1], float), np.asarray(spec[2])
    return float(pr[pts >= t].sum())


def truth_mean(spec):
    if spec[0] == "gamma":
        return (1 - spec[1]) * spec[3]
    return float(np.dot(spec[1], spec[2]))


def truth_prevalence(spec):
    if spec[0] == "gamma":
        return 1 - spec[1]
    pts, pr = np.asarray(spec[1], float), np.asarray(spec[2])
    return float(pr[pts > 0].sum())


def counts_for(rng, lam, model, r, k):
    mu = r * lam / model.factor
    if math.isinf(k):
        return rng.poisson(mu)
    return rng.negative_binomial(k, k / (k + mu))


_BOOT = {}


def bootstrap(key):
    return bootstrap_count_model(fitted_counts(*key), vd.LEVELS, vd.N_REPLICATES,
                                 n_boot=1000, seed=SEED + 1)


def boot(key):
    if key not in _BOOT:
        _BOOT[key] = bootstrap(key)
    return _BOOT[key]


def simulate_row(key, h, n, seed, n_herds):
    """The herds of one row, drawn with the row's own generator in the order
    of the serial loop: (recovery, k), true EPG, counts, herd after herd."""
    spec = HERDS[h][2]
    model = count_model(key[2], *key[:2])
    rng = np.random.default_rng(seed)
    b = boot(key)
    herds = []
    for _ in range(n_herds):
        r, k = b[rng.integers(len(b))]
        herds.append(counts_for(rng, draw(spec, rng, n), model, r, k))
    return herds


def estimate_free(key, h, herds):
    """Assumption-free limits and mean EPG for some herds of one row."""
    spec = HERDS[h][2]
    model = count_model(key[2], *key[:2])
    out = []
    for y in herds:
        above = []
        for t in THRESHOLDS:
            f = fraction_above(y, t, model, CONF)
            above.append((f["lower"] - 1e-9 <= truth_above(spec, t) <= f["upper"] + 1e-9,
                          f["upper"] - f["lower"]))
        m = herd_mean(y, model, CONF)
        lo, hi = m["ci"]
        out.append((above, (lo <= truth_mean(spec) <= hi, m["mean_epg"] / truth_mean(spec),
                            hi / lo if lo > 0 else math.inf)))
    return out


def estimate_agg(key, h, herds, seeds):
    """Gamma aggregation model for some herds of one row: chi-square
    cutoffs, and bootstrap-calibrated cutoffs with the model check."""
    spec = HERDS[h][2]
    model = count_model(key[2], *key[:2])
    out = []
    for y, seed in zip(herds, seeds):
        a0 = aggregated_estimates(y, model, THRESHOLDS, CONF, calibrate=False, check=False)
        a1 = aggregated_estimates(y, model, THRESHOLDS, CONF, calibrate=True, n_boot=N_BOOT,
                                  seed=seed)
        above = []
        for t, r0, r1 in zip(THRESHOLDS, a0["above"], a1["above"]):
            tr = truth_above(spec, t)
            (lo0, hi0), (lo1, hi1) = r0["ci"], r1["ci"]
            above.append((lo0 - 1e-9 <= tr <= hi0 + 1e-9, lo1 - 1e-9 <= tr <= hi1 + 1e-9,
                          hi1 - lo1, r1["estimate"] - tr))
        tp = truth_prevalence(spec)
        (lo0, hi0), (lo1, hi1) = a0["prevalence_ci"], a1["prevalence_ci"]
        chk = a1["model_check"]
        out.append((above, (lo0 <= tp <= hi0, lo1 <= tp <= hi1, hi1 >= 0.999),
                    (chk["gof_p"] < chk["alpha"], not all(chk["inside_free_limits"]),
                     not chk["ok"])))
    return out


def run_task(task):
    kind, key, h, herds, seeds = task
    if kind == "agg":
        return estimate_agg(key, h, herds, seeds)
    return estimate_free(key, h, herds)


def support(spec):
    """Support points and probabilities of a herd distribution; the gamma
    part on a fine quantile grid."""
    if spec[0] == "points":
        return np.asarray(spec[1], float), np.asarray(spec[2], float)
    _, p_free, shape, mean = spec
    u = (np.arange(20000) + 0.5) / 20000
    pts = gamma.ppf(u, shape, scale=mean / shape)
    return np.concatenate([[0.0], pts]), np.concatenate([[p_free], np.full(20000, (1 - p_free) / 20000)])


def identified_width(key, spec, t):
    """Width of the limits from the exact count frequencies of the herd
    (no sampling error, parameters at their estimates)."""
    model = count_model(key[2], *key[:2])
    pts, pr = support(spec)
    cs = events(model, t, CONF)
    q = _tail_matrix(model, pts, cs, model.recovery, model.k) @ pr
    extra = pts if spec[0] == "points" else None
    v = _lp_limits(model, t, cs, q, q, model.recovery, model.k, grid=extra)
    return v[1] - v[0]


def planning():
    """Section 4. One generator runs through all rows and every herd costs
    only a few draws, so this stays serial (in the main process, while the
    pool estimates the other sections)."""
    rng = np.random.default_rng(SEED + 99)
    rows = []
    for key in COMBOS:
        model = count_model(key[2], *key[:2])
        b = boot(key)
        for t in THRESHOLDS:
            for prev in (0.05, 0.2):
                n, _ = animals_needed(prev, t, model, CONF)
                hits = 0
                for _ in range(N_PLAN):
                    r, k = b[rng.integers(len(b))]
                    lam = np.where(rng.random(n) < prev, float(t), 0.0)
                    hits += counts_for(rng, lam, model, r, k).any()
                rows.append((key, t, prev, n, hits))
    return rows


def main():
    start = time.perf_counter()
    rows_free, rows_agg, s = [], [], SEED
    for key in COMBOS:
        for h in range(len(HERDS)):
            for n in (30, 100):
                s += 1
                rows_free.append((key, h, n, s))
    for key in AGG_COMBOS:
        for h in range(len(HERDS)):
            for n in ((30, 100) if HERDS[h][1] else (100,)):
                s += 1
                rows_agg.append((key, h, n, s))
    n_proc = processes()
    with Pool(n_proc) as pool:
        # the bootstraps once, in parallel; then every herd is simulated here
        _BOOT.update(zip(COMBOS, pool.map(bootstrap, COMBOS)))
        tasks, owners = [], []
        for kind, rows, size in (("agg", rows_agg, CHUNK_AGG), ("free", rows_free, CHUNK_FREE)):
            for i, (key, h, n, seed) in enumerate(rows):
                herds = simulate_row(key, h, n, seed, N_AGG[n] if kind == "agg" else N_FREE)
                if kind == "agg":
                    herds = [y for y in herds if y.any()]   # herds without a positive: skipped
                for j in range(0, len(herds), size):
                    seeds = [seed * 100000 + m for m in range(j, min(j + size, len(herds)))]
                    tasks.append((kind, key, h, herds[j:j + size], seeds))
                    owners.append((kind, i))
        print(f"{len(tasks)} tasks on {n_proc} processes (SIM_SCALE {SCALE:g}), "
              f"after {time.perf_counter() - start:.0f} s", flush=True)
        # slow aggregation-model tasks first, one task at a time per worker
        pending = pool.map_async(run_task, tasks, chunksize=1)
        ident = {(key, h, t): identified_width(key, HERDS[h][2], t)
                 for key, h, _, _ in rows_free for t in THRESHOLDS}
        plan = planning()
        parts = pending.get()
    print(f"estimation done after {time.perf_counter() - start:.0f} s", flush=True)
    results = {}
    for owner, part in zip(owners, parts):
        results.setdefault(owner, []).extend(part)
    free = []
    for i, (key, h, n, _) in enumerate(rows_free):
        items = results.get(("free", i), [])
        res = {t: [above[j] for above, _ in items] for j, t in enumerate(THRESHOLDS)}
        free.append((key, h, n, res, [m for _, m in items]))
    agg = []
    for i, (key, h, n, _) in enumerate(rows_agg):
        items = results.get(("agg", i), [])
        res = {t: [above[j] for above, _, _ in items] for j, t in enumerate(THRESHOLDS)}
        agg.append((key, h, n, res, [p for _, p, _ in items], [c for _, _, c in items]))

    lines = []

    def w(text=""):
        lines.append(text)

    w("# Validation of the herd-level results")
    w()
    w(f"Nominal confidence {CONF:.0%}. Counts are drawn from the count model fitted to the "
      "spiked samples, with a new (recovery, k) for every herd from a fresh parametric "
      "bootstrap of the spiking design (8 levels x 20), so the uncertainty of the "
      "validation study is part of the simulation. Generated by "
      "`validation/run_herd_validation.py`.")
    w()
    w("Herds (distribution of true EPG among animals):")
    w()
    for label, holds, _ in HERDS:
        w(f"- {label} ({'gamma aggregation model holds' if holds else 'gamma aggregation model does not hold'})")
    w()

    w("## 1. Fraction at or above a threshold, without assumptions (`fraction_above`)")
    w()
    w(f"{N_FREE} herds per row. Identified width: width of the limits computed from the "
      "exact count frequencies of the herd distribution, the part due to the method that "
      "no number of animals removes.")
    w()
    w("| Combination | Herd | Threshold | Animals | True fraction | Coverage | Mean width | Identified width |")
    w("|---|---|---:|---:|---:|---:|---:|---:|")
    worst = 1.0
    for key, h, n, res, _ in free:
        for t in THRESHOLDS:
            cov = np.mean([c for c, _ in res[t]])
            worst = min(worst, cov)
            w(f"| {name(key)} | {HERDS[h][0]} | {t} | {n} | {truth_above(HERDS[h][2], t):.3f} | "
              f"{cov:.3f} | {np.mean([x for _, x in res[t]]):.2f} | {ident[(key, h, t)]:.2f} |")
    w()
    w(f"- Lowest coverage: {worst:.3f}.")
    w()

    w("## 2. Fraction at or above a threshold and prevalence, gamma aggregation model (`aggregated_estimates`)")
    w()
    w(f"{N_AGG[30]} herds per row with 30 animals, {N_AGG[100]} with 100 (herds without any "
      "positive animal are skipped). Coverage with chi-square cutoffs (`calibrate=False`) and "
      f"with cutoffs calibrated by a parametric bootstrap of {N_BOOT} herds (`calibrate=True`; "
      "by default used below 60 animals). Width and bias of the calibrated intervals; bias: "
      "mean estimate minus true fraction.")
    w()
    w("| Combination | Herd | Threshold | Animals | True fraction | Coverage, chi-square | "
      "Coverage, calibrated | Mean width | Bias |")
    w("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    worst = {(True, 30): 1.0, (True, 100): 1.0, (False, 100): 1.0}
    worst0 = dict(worst)
    prev_rows, check_rows = [], []
    for key, h, n, res, prev, chk in agg:
        for t in THRESHOLDS:
            v = res[t]
            c0 = np.mean([x[0] for x in v])
            c1 = np.mean([x[1] for x in v])
            worst[(HERDS[h][1], n)] = min(worst[(HERDS[h][1], n)], c1)
            worst0[(HERDS[h][1], n)] = min(worst0[(HERDS[h][1], n)], c0)
            w(f"| {name(key)} | {HERDS[h][0]} | {t} | {n} | {truth_above(HERDS[h][2], t):.3f} | "
              f"{c0:.3f} | {c1:.3f} | {np.mean([x[2] for x in v]):.2f} | "
              f"{np.mean([x[3] for x in v]):+.3f} |")
        prev_rows.append((key, h, n, np.mean([p[0] for p in prev]), np.mean([p[1] for p in prev]),
                          np.mean([p[2] for p in prev])))
        check_rows.append((key, h, n, len(chk), np.mean([c[0] for c in chk]),
                           np.mean([c[1] for c in chk]), np.mean([c[2] for c in chk])))
    w()
    w(f"- Lowest coverage where the gamma model holds, 30 animals: chi-square "
      f"{worst0[(True, 30)]:.3f}, calibrated {worst[(True, 30)]:.3f}; 100 animals: chi-square "
      f"{worst0[(True, 100)]:.3f}, calibrated {worst[(True, 100)]:.3f}.")
    w(f"- Where the model does not hold (100 animals): chi-square {worst0[(False, 100)]:.3f}, "
      f"calibrated {worst[(False, 100)]:.3f}; see the model check below.")
    w()
    w("Prevalence of infection (any EPG above 0) under the same model:")
    w()
    w("| Combination | Herd | Animals | True prevalence | Coverage, chi-square | Coverage, calibrated | Upper limit 100% |")
    w("|---|---|---:|---:|---:|---:|---:|")
    for key, h, n, c0, c1, up in prev_rows:
        w(f"| {name(key)} | {HERDS[h][0]} | {n} | {truth_prevalence(HERDS[h][2]):.2f} | {c0:.3f} | "
          f"{c1:.3f} | {up:.0%} |")
    w()
    w(f"Model check (`model_check`): goodness-of-fit test of the counts in classes 0, 1, 2-3, "
      f"4-7, ..., 64+ (deviance, bootstrap p-value from the same {N_BOOT} herds, rejection at "
      "p < 0.05), and estimates outside the limits without assumptions. Where the gamma model "
      "holds the rejection rate is the size of the test (target 0.05); where it does not hold, "
      "its power.")
    w()
    w("| Combination | Herd | Animals | Herds | Goodness of fit rejected | Estimate outside the limits | Warning (either) |")
    w("|---|---|---:|---:|---:|---:|---:|")
    for key, h, n, nh, g, o, any_ in check_rows:
        w(f"| {name(key)} | {HERDS[h][0]} | {n} | {nh} | {g:.3f} | {o:.3f} | {any_:.3f} |")
    w()

    w("## 3. Mean EPG of the herd (`herd_mean`)")
    w()
    w(f"{N_FREE} herds per row.")
    w()
    w("| Combination | Herd | Animals | True mean EPG | Coverage | Median estimate / truth | Median upper / lower limit |")
    w("|---|---|---:|---:|---:|---:|---:|")
    worst_m = 1.0
    for key, h, n, _, mean_res in free:
        cov = np.mean([c for c, _, _ in mean_res])
        worst_m = min(worst_m, cov)
        w(f"| {name(key)} | {HERDS[h][0]} | {n} | {truth_mean(HERDS[h][2]):.0f} | {cov:.3f} | "
          f"{np.median([x for _, x, _ in mean_res]):.2f} | {np.median([x for _, _, x in mean_res]):.1f} |")
    w()
    w(f"- Lowest coverage: {worst_m:.3f}.")
    w()

    w("## 4. Animals needed to find a positive (`animals_needed`)")
    w()
    w(f"{N_PLAN} herds per row. Least favourable herd: exactly the design fraction of animals "
      "at the threshold, all others free of eggs.")
    w()
    w("| Combination | Threshold | Design fraction | Animals | P(at least one positive) |")
    w("|---|---:|---:|---:|---:|")
    worst_p = 1.0
    for key, t, prev, n, hits in plan:
        worst_p = min(worst_p, hits / N_PLAN)
        w(f"| {name(key)} | {t} | {prev:.2f} | {n} | {hits / N_PLAN:.3f} |")
    w()
    w(f"- Lowest probability: {worst_p:.3f} (target {CONF:.2f}; Monte Carlo SE "
      f"{math.sqrt(CONF * (1 - CONF) / N_PLAN):.3f}).")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("written", OUT)


if __name__ == "__main__":
    main()
