"""External validation of the count model on published spiked-sample data.

Data: validation/literature/data/studies.csv (one row per study x variant)
and levels.csv (per-level summaries transcribed from the papers, with the
table they come from). See PROTOKOL (protocol written before the extraction)
for the harmonisation rules; in short, counts = EPG / stated factor.

For every variant:
* consistency check: mean EPG x n / factor should be a whole number of eggs;
* recovery r and dispersion k from fit_summary (approximate likelihood on the
  summaries), r with a bootstrap-calibrated profile interval, k with a
  bootstrap percentile interval (of 1/k);
* proportionality (constant recovery across levels): bootstrap LR test.
Across variants:
* grid against whole chamber in the same laboratory (recovery and k);
* share of the chamber's eggs that lie in the two grids where both were read
  on the same fillings (V6), with a Clopper-Pearson interval.

Writes validation/literature/LITERATURE_REPORT.md.
Environment: N_BOOT (default 2000), SLURM_CPUS_PER_TASK or WORKERS.
"""

from concurrent.futures import ProcessPoolExecutor
import csv
import math
import os
import platform
import sys
import time
import zlib

import numpy as np
from scipy.stats import beta, chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fit_summary as fs  # noqa: E402

N_BOOT = int(os.environ.get("N_BOOT", "2000"))
OUT = os.path.join(HERE, "LITERATURE_REPORT.md")


def read(name):
    with open(os.path.join(HERE, "data", name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def num(x):
    return float(x) if x not in (None, "") else float("nan")


def designs():
    studies = {r["variant_id"]: r for r in read("studies.csv")}
    rows = read("levels.csv")
    out = {}
    for vid, meta in studies.items():
        lv = [r for r in rows if r["variant_id"] == vid]
        f = float(meta["factor_stated"])
        if any(r["scale"] != "epg" for r in lv):
            raise ValueError(f"{vid}: only the EPG scale is handled so far")
        level = [num(r["level_epg"]) for r in lv]
        n = [num(r["n"]) for r in lv]
        mean = [num(r["mean"]) / f for r in lv]
        sd = [num(r["sd"]) / f for r in lv]
        pct = [num(r["pct_positive"]) for r in lv]
        tol = [num(r.get("mean_rounding_epg")) / f for r in lv]
        sd = None if all(math.isnan(s) for s in sd) else sd
        pct = None if all(math.isnan(p) for p in pct) else pct
        d = fs.Design(level, n, mean, sd, pct, f)
        d.tol = np.nan_to_num(np.asarray(tol, dtype=float), nan=0.0)
        out[vid] = (meta, d)
    return out


def analyse(item):
    vid, (meta, d) = item
    totals = d.mean * d.n
    excess = np.abs(totals - np.round(totals)) - d.n * d.tol
    worst = float(np.nanmax(np.abs(totals - np.round(totals))))
    whole = bool(np.all(excess <= 0.01))
    disp = []
    for lv, ni, m, s in zip(d.level, d.n, d.mean, d.sd):
        if np.isnan(s) or m <= 0 or ni < 2:
            continue
        stat = (ni - 1) * s ** 2 / m  # index of dispersion, chi2(n-1) under Poisson
        disp.append((float(lv), float(m), float(s ** 2 / m), float(chi2.cdf(stat, ni - 1)), float(chi2.sf(stat, ni - 1))))
    f = fs.fit(d)
    seed = zlib.crc32(vid.encode())
    fs.bootstrap(d, f, n_boot=N_BOOT, seed=seed)
    r_lo, r_hi, cut = fs.calibrated_interval(d, f)
    k_lo, k_hi = f.interval("k")
    k_est = "sd" in f.use or "pos" in f.use
    prop = fs.proportionality_test(d, n_boot=N_BOOT, seed=seed + 1)
    return vid, {"meta": meta, "fit": f, "r_ci": (r_lo, r_hi), "cut": cut, "k_ci": (k_lo, k_hi),
                 "k_est": k_est, "prop": prop, "worst_int": worst, "whole": whole, "disp": disp, "totals": totals.tolist(),
                 "levels": d.level.tolist(), "n": int(d.n.max())}


def fmt_k(k):
    return "inf" if math.isinf(k) else f"{k:.2f}"


def main():
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK") or os.environ.get("WORKERS") or os.cpu_count())
    t0 = time.time()
    items = sorted(designs().items())
    with ProcessPoolExecutor(max_workers=min(workers, len(items))) as ex:
        res = dict(ex.map(analyse, items))

    L = ["# External validation on published spiked-sample data", "",
         f"{len(res)} data sets (study x matrix x egg source x reading), {N_BOOT} bootstrap replicates; "
         f"{platform.node()}, {time.time() - t0:.0f} s. Data: `data/studies.csv`, `data/levels.csv` "
         "(numbers transcribed from the cited tables; counts = EPG / stated factor).", "",
         "## 1. Recovery, dispersion and proportionality", "",
         "| data set | factor | levels (EPG) | n | whole eggs? | recovery r (95% calibrated profile CI) | "
         "k (95% CI) | slope b (constant recovery: b = 1) | p, b = 1 |",
         "|---|---|---|---|---|---|---|---|---|"]
    for vid, x in res.items():
        f, meta = x["fit"], x["meta"]
        lv = ", ".join(str(int(v)) for v in x["levels"])
        if not x["whole"]:
            whole = f"no (off by {x['worst_int']:.2f})"
        elif x["worst_int"] < 0.06:
            whole = "yes"
        else:
            whole = f"yes, within rounding (off by {x['worst_int']:.2f})"
        k_txt = (f"{fmt_k(f.k)} ({fmt_k(x['k_ci'][0])}-{fmt_k(x['k_ci'][1])})" if x["k_est"]
                 else "not estimable (means only; Poisson assumed)")
        L.append(f"| {vid} | {meta['factor_stated']} | {lv} | {x['n']} | {whole} | "
                 f"{f.recovery:.3f} ({x['r_ci'][0]:.3f}-{x['r_ci'][1]:.3f}) | {k_txt} | "
                 f"{x['prop']['slope']:.3f} | {x['prop']['p']:.3f} |")
    n_prop = sum(1 for x in res.values() if x["k_est"])
    ok_prop = sum(1 for x in res.values() if x["k_est"] and x["prop"]["p"] >= 0.05)
    L += ["", f"Proportionality not rejected (p >= 0.05) in {ok_prop} of {n_prop} data sets with a "
          "dispersion estimate (criterion V1: at least 80%). Data sets with means only assume Poisson "
          "variation, so their intervals and tests are too optimistic if counts are overdispersed. "
          "Amadesi 2020 reports mean accuracy to 0.1%; where the implied total is not a whole number "
          "of eggs beyond that rounding, the reported accuracy may average replicates above the true "
          "value differently (folded accuracy).", ""]

    # dispersion index
    L += ["## 2. Variance against the Poisson variance, per level", "",
          "Under random sampling of eggs the variance of the counts cannot be much below the mean "
          "(Poisson). Index = variance / mean of the counts; p (low) and p (high) are the chi-square "
          "tails of (n - 1) x index for under- and overdispersion.", "",
          "| data set | level | mean count | index | p (low) | p (high) |", "|---|---|---|---|---|---|"]
    low_flags = []
    for vid, x in res.items():
        for lv, m, idx, pl, ph in x["disp"]:
            flag = " **under**" if pl < 0.01 else (" **over**" if ph < 0.01 else "")
            if pl < 0.01:
                low_flags.append(vid)
            L.append(f"| {vid} | {int(lv)} | {m:.2f} | {idx:.2f}{flag} | {pl:.3g} | {ph:.3g} |")
    L += ["", f"Levels with significant underdispersion (p (low) < 0.01): {len(low_flags)}, in "
          f"{len(set(low_flags))} data sets. Underdispersion cannot arise from random sampling of eggs; "
          "it points to replicates that are not independent fillings, or to reported SDs that are not "
          "SDs of single counts. The count model then falls back to Poisson (k = inf), which is "
          "conservative.", ""]

    # grid against chamber
    L += ["## 3. Two grids against the whole chamber in the same laboratory", "",
          "| pair | r, two grids (f = 50) | r, whole chamber (f = 15) | ratio | k, grids | k, chamber |",
          "|---|---|---|---|---|---|"]
    for vid, x in res.items():
        if not vid.endswith("_grid"):
            continue
        cid = vid[:-5] + "_chamber"
        if cid not in res:
            continue
        g, c = x["fit"], res[cid]["fit"]
        kg = fmt_k(g.k) if x["k_est"] else "-"
        kc = fmt_k(c.k) if res[cid]["k_est"] else "-"
        L.append(f"| {vid[:-5]} | {g.recovery:.3f} ({x['r_ci'][0]:.3f}-{x['r_ci'][1]:.3f}) | "
                 f"{c.recovery:.3f} ({res[cid]['r_ci'][0]:.3f}-{res[cid]['r_ci'][1]:.3f}) | "
                 f"{c.recovery / g.recovery:.2f} | {kg} | {kc} |")
    L += ["", "For comparison, Kochanowski et al. 2013 (built-in profiles, *A. suum*/pig): two grids "
          "r = 1.008, whole chamber r = 0.740 (ratio 0.73).", ""]

    # V6
    L += ["## 4. Share of the chamber's eggs in the two grids (same fillings)", "",
          "| pair | eggs in grids / eggs in chamber, by level | pooled share p (95% CI) | "
          "geometric share | 2013 profiles |", "|---|---|---|---|---|"]
    meta_all = {vid: x["meta"] for vid, x in res.items()}
    for vid, m in meta_all.items():
        cid = m.get("same_filling_as") or ""
        if not cid or cid not in res:
            continue
        gt = np.round(res[vid]["totals"]).astype(int)
        ct = np.round(res[cid]["totals"]).astype(int)
        per = ", ".join(f"{int(lv)}: {a}/{b}" for lv, a, b in zip(res[vid]["levels"], gt, ct))
        a, b = int(gt.sum()), int(ct.sum())
        lo = beta.ppf(0.025, a, b - a + 1) if a > 0 else 0.0
        hi = beta.ppf(0.975, a + 1, b - a) if a < b else 1.0
        geo = float(m["counted_ml"]) / float(meta_all[cid]["counted_ml"])
        L.append(f"| {vid[:-5]} | {per} | {a / b:.3f} ({lo:.3f}-{hi:.3f}) | {geo:.2f} | 0.32-0.41 |")
    L += ["", "Valid only if the grids were read on the same fillings as the whole chamber "
          "(stated for 2013; inferred, not stated, for Amadesi 2020).", ""]
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))
    print(f"written {OUT.replace(os.sep, '/')}")


if __name__ == "__main__":
    main()
