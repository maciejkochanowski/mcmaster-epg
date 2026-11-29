"""Simulation check of `calibrate` (own spiked samples -> method profile).
Writes validation/CALIBRATION_REPORT.md.

Run from the repository root:  python validation/run_calibration_validation.py

Spiked-sample studies are simulated from a known count model (recovery r,
dispersion k, factor 15) and calibrated. Checked: coverage of the
profile-likelihood intervals of recovery and k at 95% and at 98.75% (the
level at which the herd calculations use them), of the LOD50 and LOD95
intervals of the count model, and, for comparison, of the intervals of the
detection curve fitted to the share of positive samples.

Parallel layout: every row has its own random generator, used only to
simulate its studies (`calibrate` draws no random numbers here). The main
process simulates the studies of each row with it, in the order of a
serial loop, and a pool of processes calibrates them in chunks of fixed
size, put back in the original order. The report is therefore the same for
any number of processes. Processes: SLURM_CPUS_PER_TASK, else the CPUs
available here (at most 8), else 2.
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mcmaster_epg.calibrate import calibrate  # noqa: E402
from mcmaster_epg.profile import model_lod  # noqa: E402

OUT = Path(__file__).resolve().parent / "CALIBRATION_REPORT.md"
SEED = 2027
FACTOR = 15.0
# SIM_SCALE (environment variable, default 1) multiplies the number of
# studies, e.g. 4 on a cluster node, or 0.05 for a quick smoke run (at least 1)
N_STUDIES = max(1, round(500 * float(os.environ.get("SIM_SCALE", 1))))
# studies per pool task (fixed, so that results do not depend on the pool),
# about 4 s of work
CHUNK = 10
DESIGNS = {
    "8 levels (15 to 300) x 20, as in Kochanowski et al. 2013":
        np.repeat([15, 25, 50, 100, 150, 200, 250, 300], 20).astype(float),
    "5 levels (25 to 400) x 10": np.repeat([25, 50, 100, 200, 400], 10).astype(float),
}
TRUTHS = [(0.40, 4.4), (0.74, math.inf), (0.55, 1.5)]
NAMES = ("r95", "k95", "r9875", "k9875", "lod50", "lod95", "curve50", "curve95")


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


def simulate(rng, levels, r, k):
    mu = r * levels / FACTOR
    return rng.poisson(mu) if math.isinf(k) else rng.negative_binomial(k, k / (k + mu))


def true_lods(r, k):
    return {p: model_lod(p, FACTOR, r, k) for p in (0.5, 0.95)}


def simulate_row(dname, r, k, seed):
    """The studies of one row, drawn with the row's own generator in the
    order of the serial loop."""
    rng = np.random.default_rng(seed)
    return [simulate(rng, DESIGNS[dname], r, k) for _ in range(N_STUDIES)]


def calibrate_studies(task):
    """Calibrate some studies of one row: per study the interval hits, whether
    a detection curve could be fitted, and the width of the recovery interval."""
    dname, r, k, studies = task
    levels = DESIGNS[dname]
    true_lod = true_lods(r, k)
    out = []
    for y in studies:
        cal = calibrate(levels, y, FACTOR, n_gof=0)
        p = cal.profile
        hits = {}
        for lv, tag in ((0.95, "95"), (0.9875, "9875")):
            (rl, rh), (kl, kh) = p.ranges(lv)
            hits["r" + tag] = rl <= r <= rh
            hits["k" + tag] = kl <= k <= kh
        width = cal.recovery_ci[1] - cal.recovery_ci[0]
        for q, tag in ((0.5, "50"), (0.95, "95")):
            _, a, b = p.lod(q)
            hits["lod" + tag] = a <= true_lod[q] <= b
        curve = cal.curve_limits is not None
        if curve:
            for q, tag in ((0.5, "50"), (0.95, "95")):
                _, a, b = cal.curve_limits["lod" + tag]
                hits["curve" + tag] = a <= true_lod[q] <= b
        out.append((hits, curve, width))
    return out


def main():
    start = time.perf_counter()
    rows, s = [], SEED
    for dname in DESIGNS:
        for r, k in TRUTHS:
            s += 1
            rows.append((dname, r, k, s))
    tasks, owners = [], []
    for i, (dname, r, k, seed) in enumerate(rows):
        studies = simulate_row(dname, r, k, seed)
        for j in range(0, len(studies), CHUNK):
            tasks.append((dname, r, k, studies[j:j + CHUNK]))
            owners.append(i)
    n_proc = processes()
    print(f"{len(tasks)} tasks on {n_proc} processes (N_STUDIES {N_STUDIES})", flush=True)
    with Pool(n_proc) as pool:
        parts = pool.map(calibrate_studies, tasks, chunksize=1)
    print(f"calibration done after {time.perf_counter() - start:.0f} s", flush=True)
    per_row = [[] for _ in rows]
    for i, part in zip(owners, parts):
        per_row[i].extend(part)
    res = []
    for (dname, r, k, _), items in zip(rows, per_row):
        hits = dict.fromkeys(NAMES, 0)
        curve_used = 0
        width = []
        for h, curve, wd in items:
            for key, v in h.items():
                hits[key] += v
            curve_used += curve
            width.append(wd)
        cov = {key: v / (curve_used if key.startswith("curve") else N_STUDIES)
               for key, v in hits.items()}
        res.append((dname, r, k, cov, float(np.mean(width)), true_lods(r, k)))

    lines = []

    def w(text=""):
        lines.append(text)

    w("# Validation of the calibration from spiked samples")
    w()
    w(f"{N_STUDIES} spiked-sample studies per row, simulated from the count model (factor "
      f"{FACTOR:g}; negative binomial, k = inf: Poisson) and calibrated with `calibrate`. "
      "Coverage of profile-likelihood intervals at 95% and at 98.75% (the level of the "
      "parameter ranges in the herd calculations), of the count-model detection limits, and "
      "for comparison of the detection curve fitted to the share of positive samples. True "
      "LOD: detection limit of the generating model. Generated by "
      "`validation/run_calibration_validation.py`.")
    w()
    w("| Design | True recovery | True k | Recovery 95% | Mean width | k 95% | Recovery 98.75% | "
      "k 98.75% | True LOD50 | LOD50 | True LOD95 | LOD95 | Curve LOD50 | Curve LOD95 |")
    w("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    worst = {}
    for d, r, k, cov, width, tl in res:
        ks = "inf" if math.isinf(k) else f"{k:g}"
        w(f"| {d} | {r:.2f} | {ks} | {cov['r95']:.3f} | {width:.3f} | {cov['k95']:.3f} | "
          f"{cov['r9875']:.3f} | {cov['k9875']:.3f} | {tl[0.5]:.1f} | {cov['lod50']:.3f} | "
          f"{tl[0.95]:.1f} | {cov['lod95']:.3f} | {cov['curve50']:.3f} | {cov['curve95']:.3f} |")
        for key, v in cov.items():
            worst[key] = min(worst.get(key, 1.0), v)
    w()
    labels = {"r95": "recovery, 95% interval", "k95": "k, 95% interval",
              "r9875": "recovery, 98.75% interval", "k9875": "k, 98.75% interval",
              "lod50": "LOD50, count model", "lod95": "LOD95, count model",
              "curve50": "LOD50, detection curve", "curve95": "LOD95, detection curve"}
    for key, v in worst.items():
        w(f"- Lowest coverage, {labels[key]}: {v:.3f}.")
    w()
    w(f"Monte Carlo SE of a 0.95 coverage with {N_STUDIES} studies: "
      f"{math.sqrt(0.95 * 0.05 / N_STUDIES):.3f}; of a 0.9875 coverage: "
      f"{math.sqrt(0.9875 * 0.0125 / N_STUDIES):.3f}.")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("written", OUT)


if __name__ == "__main__":
    main()
