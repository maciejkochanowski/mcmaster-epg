"""Herd-level analyses of openly licensed individual faecal egg counts (V7).

Input: data/herds.csv (built by prepare_herd_data.py; sources and licences in
data/herd_datasets.csv). Every herd group with at least MIN_ANIMALS animals
and one positive count is analysed with two method profiles:

* nominal: the stated factor, recovery 1, Poisson counting;
* recovery 0.8: the lower end of the McMaster recoveries found in the
  published spiking studies (LITERATURE_REPORT.md), as a sensitivity check.

For each group and threshold (200 and 500 EPG): the share of animals whose
nominal EPG (count x factor) reaches the threshold, the assumption-free
limits of `fraction_above`, and the gamma aggregation model
(`aggregated_estimates`) with its model check (goodness-of-fit p-value and
whether the estimates lie within the assumption-free limits).

Writes validation/literature/HERD_DATA_REPORT.md.
Environment: N_BOOT (default 1000), SLURM_CPUS_PER_TASK or WORKERS.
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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from mcmaster_epg.herd import aggregated_estimates, fraction_above, herd_mean  # noqa: E402
from mcmaster_epg.profile import manual_profile, nominal_profile  # noqa: E402

N_BOOT = int(os.environ.get("N_BOOT", "1000"))
MIN_ANIMALS = 15
THRESHOLDS = (200, 500)
OUT = os.path.join(HERE, "HERD_DATA_REPORT.md")


def groups():
    with open(os.path.join(HERE, "data", "herds.csv"), newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for r in rows:
        key = (r["dataset"], r["parasite"], r["group"])
        out.setdefault(key, {"factor": float(r["factor"]), "host": r["host"], "counts": []})
        out[key]["counts"].append(int(r["count"]))
    return {k: v for k, v in out.items()
            if len(v["counts"]) >= MIN_ANIMALS and any(c > 0 for c in v["counts"])}


def profiles(factor):
    return {"nominal": nominal_profile(factor, name=f"nominal x{factor:g}"),
            "recovery 0.8": manual_profile(factor, recovery=0.8, name=f"x{factor:g}, recovery 0.8")}


def analyse(job):
    key, g, pname = job
    model = profiles(g["factor"])[pname]
    y = np.asarray(g["counts"])
    free = [fraction_above(y, t, model) for t in THRESHOLDS]
    seed = zlib.crc32("|".join(key + (pname,)).encode())
    t0 = time.time()
    try:
        agg = aggregated_estimates(y, model, THRESHOLDS, n_boot=N_BOOT, seed=seed, free=free)
        err = None
    except Exception as e:  # report and continue: one herd must not stop the run
        agg, err = None, f"{type(e).__name__}: {e}"
    return key, pname, {
        "n": int(y.size), "positive": int((y > 0).sum()), "factor": g["factor"],
        "nominal_above": [float((y * g["factor"] >= t).mean()) for t in THRESHOLDS],
        "free": free, "agg": agg, "error": err, "mean": herd_mean(y, model),
        "seconds": time.time() - t0}


def pct(x):
    return f"{100 * x:.0f}"


def main():
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK") or os.environ.get("WORKERS") or os.cpu_count())
    t0 = time.time()
    gs = groups()
    jobs = [(k, g, p) for k, g in sorted(gs.items()) for p in ("nominal", "recovery 0.8")]
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as ex:
        res = list(ex.map(analyse, jobs, chunksize=1))

    L = ["# Herd-level analyses of open individual egg counts (V7)", "",
         f"{len(gs)} herd groups (at least {MIN_ANIMALS} animals and one positive count), 2 method profiles, "
         f"{N_BOOT} bootstrap herds for the model check; {platform.node()}, {time.time() - t0:.0f} s. "
         "Sources and licences: `data/herd_datasets.csv`.", "",
         "Columns per threshold t: nominal = share of animals with count x factor >= t; free = assumption-free "
         "95% limits of the fraction with true EPG >= t (`fraction_above`); model = estimate (95% CI) of the "
         "gamma aggregation model. GOF p = goodness-of-fit p-value of the aggregation model; check = "
         "`model_check.ok` (GOF p >= 0.05 and model estimates inside the free limits).", ""]
    summary = {}
    for pname in ("nominal", "recovery 0.8"):
        L += [f"## Profile: {pname}", "",
              "| data set | parasite | group | n | pos | mean EPG (95% CI) | "
              + " | ".join(f"t={t}: nominal / free / model" for t in THRESHOLDS) + " | GOF p | check |",
              "|---|---|---|---|---|---|" + "---|" * len(THRESHOLDS) + "---|---|"]
        for key, pn, x in res:
            if pn != pname:
                continue
            m = x["mean"]
            cells = []
            for j, t in enumerate(THRESHOLDS):
                f = x["free"][j]
                model_txt = "-"
                if x["agg"]:
                    a = x["agg"]["above"][j]
                    model_txt = f"{pct(a['estimate'])} ({pct(a['ci'][0])}-{pct(a['ci'][1])})"
                cells.append(f"{pct(x['nominal_above'][j])} / {pct(f['lower'])}-{pct(f['upper'])} / {model_txt}")
            if x["agg"]:
                mc = x["agg"]["model_check"]
                gof, ok = f"{mc['gof_p']:.3f}", ("ok" if mc["ok"] else "**not ok**")
                s = summary.setdefault((pname, key[0]), {"groups": 0, "gof_rej": 0, "outside": 0, "ok": 0,
                                                          "nominal_outside": 0, "cells": 0})
                s["groups"] += 1
                s["gof_rej"] += mc["gof_p"] < mc["alpha"]
                s["outside"] += not all(mc["inside_free_limits"])
                s["ok"] += mc["ok"]
                for j in range(len(THRESHOLDS)):
                    f = x["free"][j]
                    s["cells"] += 1
                    s["nominal_outside"] += not (f["lower"] - 1e-9 <= x["nominal_above"][j] <= f["upper"] + 1e-9)
            else:
                gof, ok = "-", f"error: {x['error']}" if x["error"] else "-"
            L.append(f"| {key[0]} | {key[1]} | {key[2]} | {x['n']} | {x['positive']} | "
                     f"{m['mean_epg']:.0f} ({m['ci'][0]:.0f}-{m['ci'][1]:.0f}) | " + " | ".join(cells)
                     + f" | {gof} | {ok} |")
        L.append("")
    L += ["## Summary", "",
          "| profile | data set | herd groups | GOF rejected (p < 0.05) | model estimate outside free limits | "
          "model check ok | nominal share outside free limits (group x threshold) |",
          "|---|---|---|---|---|---|---|"]
    for (pname, ds), s in sorted(summary.items()):
        L.append(f"| {pname} | {ds} | {s['groups']} | {s['gof_rej']} | {s['outside']} | {s['ok']} | "
                 f"{s['nominal_outside']} of {s['cells']} |")
    L += ["", "If the gamma model described every herd, about 5% of groups would be rejected by chance. "
          "A nominal share outside the free limits means that counting error and egg loss alone move the "
          "share of animals above the threshold beyond what the raw data suggest.", ""]
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))
    print(f"written {OUT.replace(os.sep, '/')}")


if __name__ == "__main__":
    main()
