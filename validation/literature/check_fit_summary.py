"""Self-check of fit_summary on simulated spiking designs with known recovery and k.

For every case, many data sets are simulated (negative-binomial counts, n
replicates per level), summarised as a paper would report them (mean, SD,
share of positives per level) and analysed with fit_summary:

1. agreement with `calibrate` (maximum likelihood on the raw counts of the
   same data set);
2. coverage of the bootstrap 95% intervals for recovery and k;
3. size of the proportionality test (the data are proportional, so about 5%
   rejections are expected);
4. held-out check of the share of positives (about 95% of levels should fall
   inside the 95% predictive interval).

Writes validation/literature/FIT_SUMMARY_CHECK.md.
Run: python validation/literature/check_fit_summary.py
Environment: SIM_SCALE (default 1: 250 data sets per case), N_BOOT (default
400), SLURM_CPUS_PER_TASK or WORKERS for the number of processes.
"""

from concurrent.futures import ProcessPoolExecutor
import math
import os
import platform
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
sys.path.insert(0, HERE)
from mcmaster_epg.calibrate import calibrate  # noqa: E402
import fit_summary as fs  # noqa: E402

WIDE = (50, 100, 200, 400, 800)
LOW = (15, 25, 50, 100, 200)
# name, levels, factor, recovery, k, replicates per level, report SD?
CASES = [
    ("typical", WIDE, 50.0, 0.7, 3.0, 10, True),
    ("Poisson", WIDE, 50.0, 0.5, math.inf, 10, True),
    ("few replicates", WIDE, 50.0, 0.9, 8.0, 5, True),
    ("low levels, strong dispersion", LOW, 15.0, 0.3, 2.0, 20, True),
    ("no SD reported", WIDE, 50.0, 0.7, 3.0, 10, False),
]
SIM_SCALE = float(os.environ.get("SIM_SCALE", "1"))
N_SETS = int(250 * SIM_SCALE)
N_BOOT = int(os.environ.get("N_BOOT", "400"))
OUT = os.path.join(HERE, "FIT_SUMMARY_CHECK.md")


def one_set(args):
    ci, i = args
    _, levels, factor, r, k, n, with_sd = CASES[ci]
    levels = np.asarray(levels, dtype=float)
    rng = np.random.default_rng([20261130, ci, i])
    mu = r * levels / factor
    ys = [rng.poisson(m, n) if math.isinf(k) else rng.negative_binomial(k, k / (k + m), n) for m in mu]
    sd = [y.std(ddof=1) for y in ys] if with_sd else None
    d = fs.Design(levels, [n] * len(levels), [y.mean() for y in ys], sd,
                  [100 * (y > 0).mean() for y in ys], factor)
    f = fs.fit(d)
    cal = calibrate(np.repeat(levels, n), np.concatenate(ys), factor, n_gof=0)
    fs.bootstrap(d, f, n_boot=N_BOOT, seed=i)
    r_lo, r_hi = f.interval("recovery")
    c_lo, c_hi, _ = fs.calibrated_interval(d, f)
    k_lo, k_hi = f.interval("k")
    prop_p = fs.proportionality_test(d, n_boot=N_BOOT, seed=i)["p"]
    chk = fs.predict_positives(d, n_boot=N_BOOT, seed=i)
    return (f.recovery / cal.profile.recovery - 1, r_lo <= r <= r_hi, k_lo <= k <= k_hi,
            prop_p < 0.05, sum(c["inside"] for c in chk), len(chk), f.recovery / r - 1,
            c_lo <= r <= c_hi)


def main():
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK") or os.environ.get("WORKERS") or os.cpu_count())
    t0 = time.time()
    rows = []
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for ci, (name, levels, factor, r, k, n, with_sd) in enumerate(CASES):
            res = list(ex.map(one_set, [(ci, i) for i in range(N_SETS)], chunksize=2))
            diff = np.array([x[0] for x in res])
            bias = np.array([x[6] for x in res])
            pos_in = sum(x[4] for x in res)
            pos_n = sum(x[5] for x in res)
            rows.append((name, levels, factor, r, k, n, with_sd, np.median(bias), np.median(diff),
                         np.quantile(np.abs(diff), 0.9), np.mean([x[1] for x in res]),
                         np.mean([x[2] for x in res]), np.mean([x[3] for x in res]),
                         np.mean([x[7] for x in res]),
                         (pos_in / pos_n) if pos_n else float("nan")))
            print(f"case {name}: done ({time.time() - t0:.0f} s)", flush=True)

    se = math.sqrt(0.95 * 0.05 / N_SETS)
    lines = [
        "# Check of the summary-level fit (fit_summary.py)",
        "",
        f"{N_SETS} simulated data sets per case, {N_BOOT} bootstrap replicates each; "
        f"{workers} processes on {platform.node()}, {time.time() - t0:.0f} s. "
        f"Monte Carlo SE of a coverage near 0.95: {se:.3f}.",
        "",
        "| case | levels (EPG) | factor | recovery | k | n | SD reported | median bias of recovery | "
        "median difference from `calibrate` | 90% of abs. difference below | coverage, recovery 95% CI | "
        "coverage, k 95% CI | proportionality test: rejections at 0.05 | coverage, recovery calibrated "
        "profile interval | positives inside 95% PI |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for (name, levels, factor, r, k, n, with_sd, bias, med, q90, cov_r, cov_k, rej, cov_c, pos) in rows:
        lines.append(f"| {name} | {', '.join(str(int(v)) for v in levels)} | {factor:g} | {r} | "
                     f"{'inf' if math.isinf(k) else k} | {n} | {'yes' if with_sd else 'no'} | {bias:+.3f} | "
                     f"{med:+.3f} | {q90:.3f} | {cov_r:.3f} | {cov_k:.3f} | {rej:.3f} | {cov_c:.3f} | {pos:.3f} |")
    lines += [
        "",
        "Criteria: coverage of the recovery interval (percentile or calibrated) 0.93-0.97; proportionality-test rejections "
        "0.03-0.07; positives inside the predictive interval at least 0.93. The k interval is "
        "reported for information (with k = inf, coverage means the upper limit is infinite).",
        "",
    ]
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))
    print(f"written {OUT.replace(os.sep, '/')}")


if __name__ == "__main__":
    main()
