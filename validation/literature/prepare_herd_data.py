"""Builds data/herds.csv (one row per animal: data set, herd group, parasite,
multiplication factor, egg count) from openly licensed individual faecal egg
counts. Run once on the downloaded source files; the analysis
(run_herd_data_validation.py) then reads only data/herds.csv.

Sources (see data/herd_datasets.csv for citations and licences):
* D02 Fischer et al. 2024, pigs, FLOTAC (factor 1: EPG = count). Herd group =
  farm x age group; only the first visit of each farm x age group is kept, so
  that every animal is examined once.
* D05 Amarilho-Silveira 2026, ewe lambs, McMaster factor 100 (all values are
  multiples of 100). Herd group = farm data set; first post-weaning count.
* D13 Sallé et al. 2018, horses (Poland), McMaster; values are multiples of
  25 although the stated factor is 50, so the EPG is taken as the mean of two
  chambers and the count as EPG / 25 (eggs in both chambers together).

Usage: python prepare_herd_data.py <folder with D02_..., D05_..., D13_...>
Reading the .xls file of D13 needs the xlrd package.
"""

import csv
import math
import os
import sys
from functools import reduce

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", "herds.csv")


def check_factor(values, factor, label):
    v = [int(x) for x in values if x > 0]
    g = reduce(math.gcd, v) if v else factor
    if g % factor:
        raise ValueError(f"{label}: values are not multiples of {factor} (gcd {g})")


def d02(folder):
    d = pd.read_excel(os.path.join(folder, "D02_Fischer2024_pigs", "Fischer2024_farm_egg_count_data.xlsx"),
                      sheet_name="Data")
    d["Visit"] = pd.to_datetime(d["Visit"])
    first = d.groupby(["Farm_ID", "AgeGroup"])["Visit"].transform("min")
    d = d[d["Visit"] == first]
    age = {1: "piglets", 2: "fatteners", 3: "adults"}
    rows = []
    for col, parasite in (("EPG_Strongyle", "strongyles (Oesophagostomum)"), ("EPG_Ascaris", "Ascaris suum"),
                          ("EPG_Trichuris", "Trichuris suis")):
        check_factor(d[col].dropna(), 1, f"D02 {col}")
        for _, r in d.dropna(subset=[col]).iterrows():
            rows.append(("D02", f"{r['Farm_ID']} {age.get(int(r['AgeGroup']), r['AgeGroup'])}", "pig",
                         parasite, "FLOTAC", 1, int(r[col])))
    return rows


def d05(folder):
    d = pd.read_excel(os.path.join(folder, "D05_AmarilhoSilveira_lambs", "AmarilhoSilveira2026.xlsx"))
    d = d.dropna(subset=["FEC1_FEC"])
    check_factor(d["FEC1_FEC"], 100, "D05 FEC1")
    return [("D05", f"farm {int(r['Dataset'])}", "sheep (ewe lambs)", "gastrointestinal nematodes",
             "McMaster", 100, int(r["FEC1_FEC"]) // 100) for _, r in d.iterrows()]


def d13(folder):
    d = pd.read_excel(os.path.join(folder, "D13_Salle2018_horses", "13071_2018_2858_MOESM1_ESM.xls"), header=1)
    col = [c for c in d.columns if str(c).startswith("Pre-treatment Faecal")][0]
    v = pd.to_numeric(d[col], errors="coerce").dropna()
    check_factor(v, 25, "D13")
    return [("D13", "all premises", "horse", "strongyles (cyathostomins)", "McMaster", 25, int(x) // 25)
            for x in v]


def main(folder):
    rows = d02(folder) + d05(folder) + d13(folder)
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["dataset", "group", "host", "parasite", "method", "factor", "count"])
        w.writerows(rows)
    print(f"written {OUT} ({len(rows)} rows)")


if __name__ == "__main__":
    main(sys.argv[1])
