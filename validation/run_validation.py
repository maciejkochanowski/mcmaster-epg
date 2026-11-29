"""Validation of the calculations against Kochanowski et al. 2013 and by
simulation. Writes validation/REPORT.md and validation/detection_curves.{png,pdf}.

Run from the repository root:  python validation/run_validation.py
"""

import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import beta as beta_dist
from scipy.stats import chi2, nbinom, poisson

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from mcmaster_epg import validation_data as vd  # noqa: E402
from mcmaster_epg.counts import bootstrap_count_model, fitted_counts, ln_moments  # noqa: E402
from mcmaster_epg.detection import (_loglik, fit_curve, fit_recovery, fitted,  # noqa: E402
                                    fitted_limits, fitted_recovery, goodness_of_fit, pod,
                                    pod_curve)
from mcmaster_epg.epg import negative_binomial_interval, poisson_interval  # noqa: E402
from mcmaster_epg.factors import (CHAMBER_ML, EMPIRICAL_WHOLE_CHAMBER_FACTORS,  # noqa: E402
                                  PUBLISHED_REGRESSIONS, RAYNAUD_FACTORS, geometric_factor)

OUT = Path(__file__).resolve().parent
L = np.array(vd.LEVELS, dtype=float)
N = vd.N_REPLICATES
SEED = 2013
N_GOF, N_COUNT_BOOT, N_LOD_SIM, N_DESIGN_SIM = 500, 200, 5000, 400
LABEL = {"toxocara_canis": "Toxocara canis", "trichuris": "Trichuris", "ascaris_suum": "Ascaris suum"}
VLABEL = {"one_grid": "one grid", "two_grids": "two grids", "whole_chamber": "whole chamber",
          "flotation_slide": "flotation slide"}
GROUPS = (("toxocara_canis", "dog"), ("trichuris", "dog"), ("ascaris_suum", "dog"),
          ("ascaris_suum", "pig"))
VARIANTS = ("one_grid", "two_grids", "whole_chamber", "flotation_slide")
lines = []


def w(text=""):
    lines.append(text)


def name(key):
    return f"{LABEL[key[0]]}, {key[1]}, {VLABEL[key[2]]}"


def level_index(value):
    return list(vd.LEVELS).index(value)


def first_level_reaching(prob, threshold=0.5):
    idx = np.where(np.asarray(prob) >= threshold)[0]
    return vd.LEVELS[idx[0]] if len(idx) else None


def fmt_k(k):
    return "none detected" if math.isinf(k) else f"{k:.1f}"


w("# Validation report")
w()
w("Source data: Kochanowski et al. 2013, Folia Parasitol 60:264-272, "
  "doi:10.14411/fp.2013.030, Tables 1-5 and Fig. 2 (16 combinations of species, matrix "
  "and counting variant; 8 levels from 15 to 300 eggs/g; 20 replicates each). All numbers "
  "below are produced by `validation/run_validation.py`; only published summary tables "
  "were available, not the raw replicate counts.")

# ---------------------------------------------------------------- 1
w()
w("## 1. Internal consistency of the published tables")
ok = sum(vd.published_lod_rule([p / 100 for p in vd.POSITIVE_PERCENT[k]]) == vd.PUBLISHED_LOD[k]
         for k in vd.COMBINATIONS)
w()
w(f"- Limit of detection (Table 4) recomputed from the positive rates (Table 3) with the "
  f"published rule: {ok} of {len(vd.COMBINATIONS)} agree.")
slopes_ok = sum(round(1 / v["slope"]) == EMPIRICAL_WHOLE_CHAMBER_FACTORS[k[0]]
                for k, v in PUBLISHED_REGRESSIONS.items())
w(f"- Empirical whole-chamber factors equal 1/slope of the published regressions: "
  f"{slopes_ok} of {len(PUBLISHED_REGRESSIONS)}.")
low_ok = sum(vd.COUNT_LN_MEAN[k][0] >= vd.POSITIVE_PERCENT[k][0] / 100 * math.log(2) - 0.006
             for k in vd.COMBINATIONS)
w(f"- Mean ln(count + 1) at 15 eggs/g (Tables 1-2) is at least the positive rate (Table 3) "
  f"times ln 2, as it must be: {low_ok} of 16.")
sens_rows, sens_ok = [], 0
for k in vd.COMBINATIONS:
    perc = np.array(vd.POSITIVE_PERCENT[k], dtype=float)
    above = perc[L > vd.PUBLISHED_LOD[k]]
    at_or_above = perc[L >= vd.PUBLISHED_LOD[k]]
    a = above.mean() if above.size else float("nan")
    b = at_or_above.mean()
    pub = vd.PUBLISHED_SENSITIVITY[k]
    hit = abs(a - pub) < 0.02 or abs(b - pub) < 0.02
    sens_ok += hit
    sens_rows.append((name(k), pub, a, b, "yes" if hit else "no"))
w(f"- Sensitivity (Table 5) recomputed as the mean positive rate above the limit of "
  f"detection: {sens_ok} of 16 reproduced. The other values cannot be derived from Table 3 "
  f"under either reading of \"above\" (strictly above, or at and above). Table 5 is stored "
  f"as published and is not used in any calculation.")
w()
w("| Combination | Published | Levels above LOD | Levels at and above LOD | Reproduced |")
w("|---|---:|---:|---:|---|")
for r in sens_rows:
    w(f"| {r[0]} | {r[1]:.2f} | {r[2]:.2f} | {r[3]:.2f} | {r[4]} |")

# ---------------------------------------------------------------- 2
w()
w("## 2. Detection curves fitted to the spiked samples")
w()
w("One-parameter model: POD = 1 - exp(-recovery x EPG / factor) (Wilrich and Wilrich 2009; "
  "ISO 16140-2), factor = nominal Raynaud factor. Two-parameter model: the same curve with "
  "a free slope on log dose. Both are fitted by binomial maximum likelihood; intervals are "
  f"95% profile-likelihood intervals. Fit p: parametric bootstrap of the residual deviance "
  f"of the two-parameter curve ({N_GOF} replicates, refitted). Slope p: likelihood-ratio "
  f"test of slope = 1.")
w()
w("| Combination | LOD50 (95% CI) | Slope | LOD95 (95% CI) | Published LOD | Fit p | Slope p | One-parameter recovery (95% CI) |")
w("|---|---|---:|---|---:|---:|---:|---|")
two, one, gof, slope_p = {}, {}, {}, {}
for k in vd.COMBINATIONS:
    two[k], one[k] = fitted(*k), fitted_recovery(*k)
    gof[k] = goodness_of_fit(two[k], n_boot=N_GOF, seed=SEED)
    slope_p[k] = chi2.sf(max(0.0, 2 * (two[k].loglik - one[k].loglik)), 1)
    lim = fitted_limits(*k)
    flag = " (beyond tested range)" if lim["lod95"][0] > vd.LEVELS[-1] else ""
    w(f"| {name(k)} | {lim['lod50'][0]:.0f} ({lim['lod50'][1]:.0f}-{lim['lod50'][2]:.0f}) | "
      f"{two[k].slope:.2f} | {lim['lod95'][0]:.0f} ({lim['lod95'][1]:.0f}-{lim['lod95'][2]:.0f}){flag} | "
      f"{vd.PUBLISHED_LOD[k]} | {gof[k]:.3f} | {slope_p[k]:.3f} | "
      f"{one[k].recovery:.2f} ({one[k].recovery_ci[0]:.2f}-{one[k].recovery_ci[1]:.2f}) |")
ll1, ll2 = sum(f.loglik for f in one.values()), sum(f.loglik for f in two.values())
rej = [k for k in vd.COMBINATIONS if gof[k] < 0.05]
w()
w(f"- Two-parameter curve: fit not rejected at 0.05 in {16 - len(rej)} of 16 combinations"
  f"{'' if not rej else ' (rejected: ' + '; '.join(name(k) for k in rej) + ')'}.")
w(f"- Slope differs from 1 (p < 0.05) in {sum(p < 0.05 for p in slope_p.values())} of 16; "
  f"slope is below 1 in {sum(f.slope < 1 for f in two.values())} of 16. Over all "
  f"combinations the likelihood-ratio statistic is {2 * (ll2 - ll1):.1f} on 16 df "
  f"(p = {chi2.sf(2 * (ll2 - ll1), 16):.1e}) and AIC is lower by "
  f"{(-2 * ll1 + 32) - (-2 * ll2 + 64):.1f} for the two-parameter curves. The detection curves rise more slowly "
  f"than Poisson counting alone predicts, so the two-parameter curve is the reported one.")
slide = [k for k in vd.COMBINATIONS if k[2] == "flotation_slide"]
w(f"- Flotation slide: one-parameter recovery relative to the nominal factor 7 is "
  f"{min(one[k].recovery for k in slide):.2f}-{max(one[k].recovery for k in slide):.2f}.")
w(f"- LOD95 lies beyond the highest tested level (300 eggs/g) in "
  f"{sum(two[k].lod(0.95) > 300 for k in vd.COMBINATIONS)} of 16 combinations; those values "
  f"are extrapolations.")

# ---------------------------------------------------------------- 3
w()
w("## 3. Agreement with the published limits of detection")
agree = {}
for tag in ("textbook", "one", "two"):
    exact = near = 0
    for k in vd.COMBINATIONS:
        prob = {"textbook": pod(L, RAYNAUD_FACTORS[k[2]], 1.0), "one": one[k].pod(L),
                "two": two[k].pod(L)}[tag]
        lvl = first_level_reaching(prob)
        d = None if lvl is None else abs(level_index(lvl) - level_index(vd.PUBLISHED_LOD[k]))
        exact += d == 0
        near += d is not None and d <= 1
    agree[tag] = (exact, near)
rng = np.random.default_rng(SEED)
exp_exact = exp_near = 0.0
for k in vd.COMBINATIONS:
    prob = two[k].pod(L)
    model = level_index(first_level_reaching(prob))
    sims = rng.binomial(N, prob, size=(N_LOD_SIM, len(L))) / N
    hit = near = 0
    for row in sims:
        lvl = vd.published_lod_rule(row)
        if lvl is not None:
            d = abs(level_index(lvl) - model)
            hit += d == 0
            near += d <= 1
    exp_exact += hit / N_LOD_SIM
    exp_near += near / N_LOD_SIM
w()
w("The published limit is read from 20 replicates on a grid of 8 levels, so it is itself a "
  "noisy quantity. Model limit = first tested level with POD of at least 50%.")
w()
w("| | Same level | Within one level |")
w("|---|---:|---:|")
w(f"| Textbook Poisson (recovery 1) | {agree['textbook'][0]} of 16 | {agree['textbook'][1]} of 16 |")
w(f"| One-parameter fit | {agree['one'][0]} of 16 | {agree['one'][1]} of 16 |")
w(f"| Two-parameter fit | {agree['two'][0]} of 16 | {agree['two'][1]} of 16 |")
w(f"| Expected if the two-parameter fit were exactly true (simulation, {N_LOD_SIM} per "
  f"combination) | {exp_exact:.1f} of 16 | {exp_near:.1f} of 16 |")
w()
w("Exact agreement with the published level is not a usable acceptance criterion: a "
  "correct model would not reach 16 of 16 either. The fit of the whole curve (section 2) is.")

# ---------------------------------------------------------------- 4
w()
w("## 4. Count model (Tables 1 and 2)")
w()
w("Counts are modelled as negative binomial with mean recovery x EPG / factor and "
  "dispersion k, fitted by least squares to the published mean and SD of ln(count + 1). "
  f"Intervals: parametric bootstrap, {N_COUNT_BOOT} replicates, 2.5th-97.5th percentile. "
  "Effective factor = nominal factor / recovery.")
w()
w("| Combination | Recovery (95% CI) | k (95% CI) | Nominal factor | Effective factor (95% CI) | Published empirical factor |")
w("|---|---|---|---:|---|---:|")
cnt, boot = {}, {}
for k in vd.COMBINATIONS:
    cnt[k] = fitted_counts(*k)
    boot[k] = bootstrap_count_model(cnt[k], L, N, n_boot=N_COUNT_BOOT, seed=SEED)
    r_lo, r_hi = np.percentile(boot[k][:, 0], [2.5, 97.5])
    kb = np.where(np.isinf(boot[k][:, 1]), 1e12, boot[k][:, 1])
    k_lo, k_hi = np.percentile(kb, [2.5, 97.5])
    k_txt = f"{fmt_k(cnt[k].k)} ({k_lo:.1f} to {'no upper limit' if k_hi >= 1e11 else f'{k_hi:.1f}'})"
    pub = EMPIRICAL_WHOLE_CHAMBER_FACTORS[k[0]] if k[2] == "whole_chamber" else None
    w(f"| {name(k)} | {cnt[k].recovery:.2f} ({r_lo:.2f}-{r_hi:.2f}) | {k_txt} | "
      f"{cnt[k].factor:.0f} | {cnt[k].factor / cnt[k].recovery:.0f} "
      f"({cnt[k].factor / r_hi:.0f}-{cnt[k].factor / r_lo:.0f}) | "
      f"{'' if pub is None else f'{pub:.0f}'} |")


def count_rmse(k, recovery, disp):
    m, s, _ = ln_moments(recovery * L / RAYNAUD_FACTORS[k[2]], disp)
    return (np.sqrt(np.mean((m - np.array(vd.COUNT_LN_MEAN[k])) ** 2)),
            np.sqrt(np.mean((s - np.array(vd.COUNT_LN_SD[k])) ** 2)))


models = {"Textbook Poisson (recovery 1)": lambda k: count_rmse(k, 1.0, None),
          "Poisson with fitted recovery": lambda k: count_rmse(k, cnt[k].recovery, None),
          "Negative binomial (recovery and k)": lambda k: count_rmse(k, cnt[k].recovery, cnt[k].k)}
w()
w("Root-mean-square error of the predicted summaries, averaged over 16 combinations:")
w()
w("| Model | Mean of ln(count + 1) | SD of ln(count + 1) |")
w("|---|---:|---:|")
for label, fn in models.items():
    e = np.mean([fn(k) for k in vd.COMBINATIONS], axis=0)
    w(f"| {label} | {e[0]:.3f} | {e[1]:.3f} |")
mae_cnt = np.mean([np.abs(cnt[k].pod(L) * 100 - np.array(vd.POSITIVE_PERCENT[k])).mean()
                   for k in vd.COMBINATIONS])
mae_two = np.mean([np.abs(two[k].pod(L) * 100 - np.array(vd.POSITIVE_PERCENT[k])).mean()
                   for k in vd.COMBINATIONS])
w()
w(f"Cross-check between data types: positive rates implied by the count model differ from "
  f"Table 3 by {mae_cnt:.1f} percentage points on average (two-parameter detection curve "
  f"fitted to Table 3 itself: {mae_two:.1f}).")
w()
w("### Published whole-chamber factors and the regression intercept")
w()
w("The published factors are 1/slope of regressions that have a positive intercept. Applied "
  "as a plain multiplier they return more than was added. Expected count from the published "
  "regression, multiplied by the factor, relative to the eggs added:")
w()
w("| Species, matrix | Published factor | Fitted range | At lower end of range | At 300 eggs/g | Count-model factor |")
w("|---|---:|---|---:|---:|---:|")
for sm in GROUPS:
    reg = PUBLISHED_REGRESSIONS[sm]
    fac = EMPIRICAL_WHOLE_CHAMBER_FACTORS[sm[0]]
    ratio = [fac * (reg["slope"] * e + reg["intercept"]) / e for e in (reg["range"][0], 300)]
    c = cnt[sm + ("whole_chamber",)]
    w(f"| {LABEL[sm[0]]}, {sm[1]} | {fac:.0f} | {reg['range'][0]}-{reg['range'][1]} | "
      f"{ratio[0]:.2f} | {ratio[1]:.2f} | {c.factor / c.recovery:.0f} |")
w()
w("### Whole-chamber factor: 15 or 10")
w()
w(f"The nominal whole-chamber factor 15 corresponds to 1.0 ml, the chamber holds "
  f"{CHAMBER_ML} ml (geometric factor {geometric_factor(CHAMBER_ML):.0f}). Recovery relative "
  f"to the nominal factors, from the count model:")
w()
w("| Species, matrix | One grid | Two grids | Whole chamber (factor 15) | Whole chamber (factor 10) |")
w("|---|---:|---:|---:|---:|")
for sm in GROUPS:
    r = [cnt[sm + (v,)].recovery for v in ("one_grid", "two_grids", "whole_chamber")]
    w(f"| {LABEL[sm[0]]}, {sm[1]} | {r[0]:.2f} | {r[1]:.2f} | {r[2]:.2f} | {r[2] * 10 / 15:.2f} |")
w()
w("Detection data, likelihood-ratio test that the three chamber variants share one "
  "recovery (one-parameter model, 2 df):")
w()
w("| Species, matrix | p with factor 15 | p with factor 10 |")
w("|---|---:|---:|")
chamber = ("one_grid", "two_grids", "whole_chamber")
for sm in GROUPS:
    sep = sum(one[sm + (v,)].loglik for v in chamber)
    row = []
    for whole in (15.0, geometric_factor(CHAMBER_ML)):
        fac = {"one_grid": 100.0, "two_grids": 50.0, "whole_chamber": whole}

        def nll(t, fac=fac, sm=sm):
            return -sum(_loglik(pod(L, fac[v], math.exp(t)),
                                np.array(vd.positives(sm + (v,)), dtype=float), N)
                        for v in chamber)
        best = minimize_scalar(nll, bounds=(-9, 5), method="bounded", options={"xatol": 1e-10})
        row.append(chi2.sf(max(0.0, 2 * (sep + best.fun)), 2))
    w(f"| {LABEL[sm[0]]}, {sm[1]} | {row[0]:.3f} | {row[1]:.3f} |")

# ---------------------------------------------------------------- 5
w()
w("## 5. Out-of-sample checks")
w()
w("### 5.1 Dog faeces to pig faeces (Ascaris suum, independent samples)")
w()
w("| Variant | LOD50 dog | LOD50 pig | p (same curve, 2 df) | Error of pig positive rates predicted from the dog curve (percentage points) |")
w("|---|---:|---:|---:|---:|")
for v in VARIANTS:
    kd, kp = ("ascaris_suum", "dog", v), ("ascaris_suum", "pig", v)
    xd, xp = np.array(vd.positives(kd)), np.array(vd.positives(kp))
    pooled = fit_curve(np.concatenate([L, L]), np.concatenate([xd, xp]), N)
    p = chi2.sf(max(0.0, 2 * (two[kd].loglik + two[kp].loglik - pooled.loglik)), 2)
    mae = np.abs(two[kd].pod(L) * 100 - np.array(vd.POSITIVE_PERCENT[kp])).mean()
    w(f"| {VLABEL[v]} | {two[kd].lod50:.0f} | {two[kp].lod50:.0f} | {p:.3f} | {mae:.1f} |")

w()
w("### 5.2 Leave-one-level-out prediction (16 combinations, 128 cells)")
err = {"two": [], "one": [], "textbook": []}
for k in vd.COMBINATIONS:
    x = np.array(vd.positives(k))
    fac = RAYNAUD_FACTORS[k[2]]
    for i in range(len(L)):
        keep = np.arange(len(L)) != i
        obs = x[i] / N * 100
        err["two"].append(abs(fit_curve(L[keep], x[keep], N).pod(L[i]) * 100 - obs))
        err["one"].append(abs(fit_recovery(L[keep], x[keep], N, fac).pod(L[i]) * 100 - obs))
        err["textbook"].append(abs(pod(L[i], fac, 1.0) * 100 - obs))
floor = np.mean([np.abs(rng.binomial(N, two[k].pod(L), size=(4000, len(L))) / N
                        - two[k].pod(L)).mean() for k in vd.COMBINATIONS]) * 100
w()
w("| Model | Mean absolute error (percentage points) |")
w("|---|---:|")
w(f"| Two-parameter curve, level left out | {np.mean(err['two']):.1f} |")
w(f"| One-parameter curve, level left out | {np.mean(err['one']):.1f} |")
w(f"| Textbook Poisson (recovery 1), nothing fitted | {np.mean(err['textbook']):.1f} |")
w(f"| Binomial sampling error alone (20 replicates) | {floor:.1f} |")

# ---------------------------------------------------------------- 6
w()
w("## 6. Confidence interval for EPG under different conditions")
w()
w("Exact coverage of the 95% interval for the mean count (sum over the count "
  "distribution, no simulation), over mean counts from 0.05 to 60.")
w()
grid = np.concatenate([np.arange(0.05, 5, 0.05), np.arange(5, 60.01, 0.5)])
counts = np.arange(0, 3000)
p_bounds = np.array([poisson_interval(int(c)) for c in counts])


def coverage(bounds, mu, k=None, target=None):
    target = mu if target is None else target
    inside = (bounds[:, 0] <= target) & (target <= bounds[:, 1])
    pmf = poisson.pmf(counts, mu) if k is None else nbinom.pmf(counts, k, k / (k + mu))
    return pmf[inside].sum()


w("| Interval | True count distribution | Minimum coverage | Mean coverage | Coverage at mean count 2 | at 10 | at 30 |")
w("|---|---|---:|---:|---:|---:|---:|")
for label, k in (("Poisson", None), ("negative binomial, k = 24", 24.0),
                 ("negative binomial, k = 4.4", 4.4), ("negative binomial, k = 1.7", 1.7)):
    cov = np.array([coverage(p_bounds, m, k) for m in grid])
    w(f"| Poisson | {label} | {cov.min():.3f} | {cov.mean():.3f} | "
      f"{coverage(p_bounds, 2, k):.3f} | {coverage(p_bounds, 10, k):.3f} | "
      f"{coverage(p_bounds, 30, k):.3f} |")
nb_counts = np.arange(0, 800)
for k_assumed, k_true in ((24.0, 24.0), (4.4, 4.4), (1.7, 1.7), (4.4, 2.0), (4.4, 10.0)):
    b = np.array([negative_binomial_interval(int(c), k_assumed) for c in nb_counts])
    pad = np.vstack([b, np.tile([np.inf, np.inf], (len(counts) - len(b), 1))])
    cov = np.array([coverage(pad, m, k_true) for m in grid])
    w(f"| Negative binomial, k = {k_assumed:g} | negative binomial, k = {k_true:g} | "
      f"{cov.min():.3f} | {cov.mean():.3f} | {coverage(pad, 2, k_true):.3f} | "
      f"{coverage(pad, 10, k_true):.3f} | {coverage(pad, 30, k_true):.3f} |")
w()
w("Coverage of the true EPG when eggs are lost (Poisson counts, whole chamber): nominal "
  "interval = count x 15; corrected interval = count x 15 / recovery.")
w()
w("| True EPG | Recovery | Nominal interval covers true EPG | Corrected interval covers true EPG |")
w("|---:|---:|---:|---:|")
for epg in (50, 150, 300):
    for rec in (15 / 21, 15 / 28, 15 / 46):
        mu = rec * epg / 15
        w(f"| {epg} | {rec:.2f} | {coverage(p_bounds, mu, target=epg / 15):.3f} | "
          f"{coverage(p_bounds, mu):.3f} |")

# ---------------------------------------------------------------- 7
w()
w("## 7. Limit-of-detection estimator in the published design (simulation)")
w()
w(f"8 levels, 20 replicates, {N_DESIGN_SIM} simulated studies per row, two-parameter curve "
  "fitted to each. Ratios are estimate / truth.")
w()
w("| True LOD50 | True slope | Median LOD50 ratio | LOD50 interval covers truth | Median LOD95 ratio | LOD95 interval covers truth | One-parameter fit: median LOD50 ratio | One-parameter fit: median LOD95 ratio |")
w("|---:|---:|---:|---:|---:|---:|---:|---:|")
rng = np.random.default_rng(SEED + 1)
for lod50, slope in ((25, 0.8), (60, 0.6), (160, 0.9), (12, 1.3), (40, 1.0)):
    prob = pod_curve(L, lod50, slope)
    true95 = lod50 * (math.log(20) / math.log(2)) ** (1 / slope)
    r50, r95, c50, c95, o50, o95, done = [], [], 0, 0, [], [], 0
    while done < N_DESIGN_SIM:
        x = rng.binomial(N, prob)
        if x.sum() == 0 or x.sum() == N * len(L):
            continue
        done += 1
        f = fit_curve(L, x, N)
        r50.append(f.lod50 / lod50)
        r95.append(f.lod(0.95) / true95)
        lo, hi = f.lod_ci(0.5)
        c50 += lo <= lod50 <= hi
        lo, hi = f.lod_ci(0.95)
        c95 += lo <= true95 <= hi
        g = fit_recovery(L, x, N, 1.0)
        o50.append(g.lod() / lod50)
        o95.append(g.lod(0.95) / true95)
    w(f"| {lod50} | {slope} | {np.median(r50):.2f} | {c50 / N_DESIGN_SIM:.3f} | "
      f"{np.median(r95):.2f} | {c95 / N_DESIGN_SIM:.3f} | {np.median(o50):.2f} | "
      f"{np.median(o95):.2f} |")

(OUT / "REPORT.md").write_text("\n".join(lines) + "\n")

# ---------------------------------------------------------------- figure
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import scienceplots  # noqa: E402,F401

plt.style.use(["science", "no-latex"])
plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
                     "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7})
fig, axes = plt.subplots(4, 4, figsize=(7.2, 6.6), sharex=True, sharey=True)
xx = np.linspace(0.5, 310, 300)
for i, sm in enumerate(GROUPS):
    for j, v in enumerate(VARIANTS):
        ax, k = axes[i, j], sm + (v,)
        x = np.array(vd.positives(k))
        lo = np.where(x == 0, 0, beta_dist.ppf(0.025, x, N - x + 1))
        hi = np.where(x == N, 1, beta_dist.ppf(0.975, x + 1, N - x))
        ax.plot(xx, pod(xx, RAYNAUD_FACTORS[v], 1.0), color="0.6", lw=0.8, ls="--")
        ax.plot(xx, two[k].pod(xx), color="black", lw=1.0)
        ax.errorbar(L, x / N, yerr=[x / N - lo, hi - x / N], fmt="o", ms=2.6, color="black",
                    mfc="white", mew=0.7, elinewidth=0.5, capsize=0)
        ax.axvline(vd.PUBLISHED_LOD[k], color="0.35", lw=0.6, ls=":")
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlim(0, 315)
        ax.text(0.97, 0.06, f"LOD50 {two[k].lod50:.0f}\nslope {two[k].slope:.2f}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=6)
        if i == 0:
            ax.set_title(VLABEL[v].capitalize())
        if j == 0:
            ax.set_ylabel(f"{LABEL[sm[0]]}, {sm[1]} faeces\nProbability of detection")
        if i == 3:
            ax.set_xlabel("Eggs added per gram")
handles = [plt.Line2D([], [], color="black", lw=1.0, label="Fitted curve"),
           plt.Line2D([], [], color="0.6", lw=0.8, ls="--", label="Textbook Poisson, nominal factor"),
           plt.Line2D([], [], color="0.35", lw=0.6, ls=":", label="Published limit of detection"),
           plt.Line2D([], [], color="black", marker="o", mfc="white", ms=3, lw=0.5,
                      label="Observed, 20 replicates, 95% interval")]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=6.5)
fig.tight_layout(rect=(0, 0.035, 1, 1))
fig.savefig(OUT / "detection_curves.png", dpi=300)
fig.savefig(OUT / "detection_curves.pdf")
print("written", OUT / "REPORT.md")
