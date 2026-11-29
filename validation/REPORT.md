# Validation report

Source data: Kochanowski et al. 2013, Folia Parasitol 60:264-272, doi:10.14411/fp.2013.030, Tables 1-5 and Fig. 2 (16 combinations of species, matrix and counting variant; 8 levels from 15 to 300 eggs/g; 20 replicates each). All numbers below are produced by `validation/run_validation.py`; only published summary tables were available, not the raw replicate counts.

## 1. Internal consistency of the published tables

- Limit of detection (Table 4) recomputed from the positive rates (Table 3) with the published rule: 16 of 16 agree.
- Empirical whole-chamber factors equal 1/slope of the published regressions: 4 of 4.
- Mean ln(count + 1) at 15 eggs/g (Tables 1-2) is at least the positive rate (Table 3) times ln 2, as it must be: 16 of 16.
- Sensitivity (Table 5) recomputed as the mean positive rate above the limit of detection: 4 of 16 reproduced. The other values cannot be derived from Table 3 under either reading of "above" (strictly above, or at and above). Table 5 is stored as published and is not used in any calculation.

| Combination | Published | Levels above LOD | Levels at and above LOD | Reproduced |
|---|---:|---:|---:|---|
| Toxocara canis, dog, one grid | 85.00 | 70.00 | 72.50 | no |
| Toxocara canis, dog, two grids | 86.25 | 83.75 | 79.00 | no |
| Toxocara canis, dog, whole chamber | 91.66 | 91.67 | 86.43 | yes |
| Toxocara canis, dog, flotation slide | 85.00 | 86.67 | 81.43 | no |
| Trichuris, dog, one grid | 88.75 | 87.50 | 81.00 | no |
| Trichuris, dog, two grids | 94.00 | 89.00 | 83.33 | no |
| Trichuris, dog, whole chamber | 96.43 | 96.43 | 93.12 | yes |
| Trichuris, dog, flotation slide | 91.25 | 91.25 | 88.00 | yes |
| Ascaris suum, dog, one grid | 85.00 | 78.75 | 76.00 | no |
| Ascaris suum, dog, two grids | 90.83 | 86.67 | 83.57 | no |
| Ascaris suum, dog, whole chamber | 96.43 | 97.14 | 93.75 | no |
| Ascaris suum, dog, flotation slide | 92.50 | 92.50 | 87.86 | yes |
| Ascaris suum, pig, one grid | 80.00 | 85.00 | 79.17 | no |
| Ascaris suum, pig, two grids | 90.83 | 90.00 | 85.71 | no |
| Ascaris suum, pig, whole chamber | 97.14 | 96.43 | 91.88 | no |
| Ascaris suum, pig, flotation slide | 90.83 | 92.50 | 86.43 | no |

## 2. Detection curves fitted to the spiked samples

One-parameter model: POD = 1 - exp(-recovery x EPG / factor) (Wilrich and Wilrich 2009; ISO 16140-2), factor = nominal Raynaud factor. Two-parameter model: the same curve with a free slope on log dose. Both are fitted by binomial maximum likelihood; intervals are 95% profile-likelihood intervals. Fit p: parametric bootstrap of the residual deviance of the two-parameter curve (500 replicates, refitted). Slope p: likelihood-ratio test of slope = 1.

| Combination | LOD50 (95% CI) | Slope | LOD95 (95% CI) | Published LOD | Fit p | Slope p | One-parameter recovery (95% CI) |
|---|---|---:|---|---:|---:|---:|---|
| Toxocara canis, dog, one grid | 163 (122-232) | 0.87 | 883 (507-2807) (beyond tested range) | 250 | 0.698 | 0.454 | 0.43 (0.33-0.55) |
| Toxocara canis, dog, two grids | 64 (42-88) | 0.77 | 431 (290-865) (beyond tested range) | 100 | 0.988 | 0.087 | 0.46 (0.36-0.57) |
| Toxocara canis, dog, whole chamber | 25 (14-37) | 0.81 | 154 (111-240) | 25 | 0.396 | 0.143 | 0.33 (0.26-0.43) |
| Toxocara canis, dog, flotation slide | 33 (18-49) | 0.70 | 267 (185-476) | 25 | 0.356 | 0.013 | 0.10 (0.08-0.13) |
| Trichuris, dog, one grid | 58 (38-80) | 0.80 | 359 (250-668) (beyond tested range) | 100 | 0.464 | 0.151 | 1.03 (0.82-1.29) |
| Trichuris, dog, two grids | 31 (16-48) | 0.67 | 277 (187-539) | 50 | 0.796 | 0.009 | 0.75 (0.59-0.94) |
| Trichuris, dog, whole chamber | 11 (3-17) | 1.15 | 39 (27-74) | 15 | 0.152 | 0.725 | 1.07 (0.76-1.50) |
| Trichuris, dog, flotation slide | 31 (15-48) | 0.64 | 304 (198-650) (beyond tested range) | 100 | 0.092 | 0.005 | 0.10 (0.08-0.13) |
| Ascaris suum, dog, one grid | 62 (36-90) | 0.62 | 651 (377-2008) (beyond tested range) | 100 | 0.742 | 0.003 | 0.83 (0.66-1.03) |
| Ascaris suum, dog, two grids | 17 (6-31) | 0.53 | 267 (167-627) | 25 | 0.220 | 0.000 | 0.89 (0.70-1.12) |
| Ascaris suum, dog, whole chamber | 8 (2-14) | 0.83 | 45 (30-84) | 15 | 0.784 | 0.584 | 1.09 (0.78-1.53) |
| Ascaris suum, dog, flotation slide | 18 (8-29) | 0.70 | 147 (101-250) | 25 | 0.452 | 0.029 | 0.18 (0.14-0.23) |
| Ascaris suum, pig, one grid | 50 (32-70) | 0.79 | 320 (227-557) (beyond tested range) | 50 | 0.804 | 0.109 | 1.14 (0.91-1.43) |
| Ascaris suum, pig, two grids | 18 (7-32) | 0.57 | 234 (152-484) | 25 | 0.576 | 0.000 | 0.94 (0.74-1.18) |
| Ascaris suum, pig, whole chamber | 14 (6-19) | 1.43 | 38 (27-68) | 15 | 0.242 | 0.335 | 0.97 (0.69-1.36) |
| Ascaris suum, pig, flotation slide | 26 (15-37) | 0.89 | 134 (96-206) | 25 | 0.904 | 0.463 | 0.17 (0.13-0.22) |

- Two-parameter curve: fit not rejected at 0.05 in 16 of 16 combinations.
- Slope differs from 1 (p < 0.05) in 7 of 16; slope is below 1 in 14 of 16. Over all combinations the likelihood-ratio statistic is 76.3 on 16 df (p = 7.6e-10) and AIC is lower by 44.3 for the two-parameter curves. The detection curves rise more slowly than Poisson counting alone predicts, so the two-parameter curve is the reported one.
- Flotation slide: one-parameter recovery relative to the nominal factor 7 is 0.10-0.18.
- LOD95 lies beyond the highest tested level (300 eggs/g) in 6 of 16 combinations; those values are extrapolations.

## 3. Agreement with the published limits of detection

The published limit is read from 20 replicates on a grid of 8 levels, so it is itself a noisy quantity. Model limit = first tested level with POD of at least 50%.

| | Same level | Within one level |
|---|---:|---:|
| Textbook Poisson (recovery 1) | 6 of 16 | 14 of 16 |
| One-parameter fit | 7 of 16 | 16 of 16 |
| Two-parameter fit | 10 of 16 | 16 of 16 |
| Expected if the two-parameter fit were exactly true (simulation, 5000 per combination) | 8.8 of 16 | 15.4 of 16 |

Exact agreement with the published level is not a usable acceptance criterion: a correct model would not reach 16 of 16 either. The fit of the whole curve (section 2) is.

## 4. Count model (Tables 1 and 2)

Counts are modelled as negative binomial with mean recovery x EPG / factor and dispersion k, fitted by least squares to the published mean and SD of ln(count + 1). Intervals: parametric bootstrap, 200 replicates, 2.5th-97.5th percentile. Effective factor = nominal factor / recovery.

| Combination | Recovery (95% CI) | k (95% CI) | Nominal factor | Effective factor (95% CI) | Published empirical factor |
|---|---|---|---:|---|---:|
| Toxocara canis, dog, one grid | 0.44 (0.33-0.53) | 12.8 (1.9 to no upper limit) | 100 | 229 (189-306) |  |
| Toxocara canis, dog, two grids | 0.42 (0.35-0.50) | 7.8 (2.4 to no upper limit) | 50 | 118 (100-143) |  |
| Toxocara canis, dog, whole chamber | 0.40 (0.35-0.43) | 4.4 (2.8 to 9.7) | 15 | 38 (35-43) | 46 |
| Toxocara canis, dog, flotation slide | 0.16 (0.14-0.19) | 1.7 (1.1 to 2.8) | 7 | 43 (37-51) |  |
| Trichuris, dog, one grid | 0.80 (0.69-0.93) | none detected (5.2 to no upper limit) | 100 | 124 (108-145) |  |
| Trichuris, dog, two grids | 0.80 (0.72-0.89) | 17.8 (5.8 to no upper limit) | 50 | 62 (56-69) |  |
| Trichuris, dog, whole chamber | 0.70 (0.65-0.75) | 24.5 (11.7 to no upper limit) | 15 | 21 (20-23) | 28 |
| Trichuris, dog, flotation slide | 0.11 (0.09-0.12) | 3.6 (2.1 to 11.2) | 7 | 65 (56-76) |  |
| Ascaris suum, dog, one grid | 0.99 (0.83-1.14) | 4.0 (1.9 to no upper limit) | 100 | 101 (88-120) |  |
| Ascaris suum, dog, two grids | 0.99 (0.86-1.10) | 5.0 (2.9 to 16.2) | 50 | 51 (46-58) |  |
| Ascaris suum, dog, whole chamber | 0.72 (0.66-0.77) | 24.1 (11.7 to no upper limit) | 15 | 21 (19-23) | 21 |
| Ascaris suum, dog, flotation slide | 0.19 (0.16-0.21) | 4.1 (2.4 to 8.7) | 7 | 38 (33-43) |  |
| Ascaris suum, pig, one grid | 1.03 (0.89-1.16) | 5.5 (2.1 to no upper limit) | 100 | 97 (86-112) |  |
| Ascaris suum, pig, two grids | 1.01 (0.88-1.13) | 5.8 (3.2 to 32.5) | 50 | 50 (44-57) |  |
| Ascaris suum, pig, whole chamber | 0.74 (0.69-0.79) | none detected (33.1 to no upper limit) | 15 | 20 (19-22) | 21 |
| Ascaris suum, pig, flotation slide | 0.18 (0.16-0.20) | 6.9 (3.8 to 27.0) | 7 | 39 (35-44) |  |

Root-mean-square error of the predicted summaries, averaged over 16 combinations:

| Model | Mean of ln(count + 1) | SD of ln(count + 1) |
|---|---:|---:|
| Textbook Poisson (recovery 1) | 0.627 | 0.172 |
| Poisson with fitted recovery | 0.124 | 0.117 |
| Negative binomial (recovery and k) | 0.108 | 0.075 |

Cross-check between data types: positive rates implied by the count model differ from Table 3 by 6.6 percentage points on average (two-parameter detection curve fitted to Table 3 itself: 4.3).

### Published whole-chamber factors and the regression intercept

The published factors are 1/slope of regressions that have a positive intercept. Applied as a plain multiplier they return more than was added. Expected count from the published regression, multiplied by the factor, relative to the eggs added:

| Species, matrix | Published factor | Fitted range | At lower end of range | At 300 eggs/g | Count-model factor |
|---|---:|---|---:|---:|---:|
| Toxocara canis, dog | 46 | 150-300 | 1.28 | 1.14 | 38 |
| Trichuris, dog | 28 | 50-300 | 1.95 | 1.16 | 21 |
| Ascaris suum, dog | 21 | 100-300 | 1.12 | 1.05 | 21 |
| Ascaris suum, pig | 21 | 50-300 | 1.06 | 1.01 | 20 |

### Whole-chamber factor: 15 or 10

The nominal whole-chamber factor 15 corresponds to 1.0 ml, the chamber holds 1.5 ml (geometric factor 10). Recovery relative to the nominal factors, from the count model:

| Species, matrix | One grid | Two grids | Whole chamber (factor 15) | Whole chamber (factor 10) |
|---|---:|---:|---:|---:|
| Toxocara canis, dog | 0.44 | 0.42 | 0.40 | 0.26 |
| Trichuris, dog | 0.80 | 0.80 | 0.70 | 0.47 |
| Ascaris suum, dog | 0.99 | 0.99 | 0.72 | 0.48 |
| Ascaris suum, pig | 1.03 | 1.01 | 0.74 | 0.49 |

Detection data, likelihood-ratio test that the three chamber variants share one recovery (one-parameter model, 2 df):

| Species, matrix | p with factor 15 | p with factor 10 |
|---|---:|---:|
| Toxocara canis, dog | 0.175 | 0.000 |
| Trichuris, dog | 0.087 | 0.088 |
| Ascaris suum, dog | 0.418 | 0.639 |
| Ascaris suum, pig | 0.461 | 0.023 |

## 5. Out-of-sample checks

### 5.1 Dog faeces to pig faeces (Ascaris suum, independent samples)

| Variant | LOD50 dog | LOD50 pig | p (same curve, 2 df) | Error of pig positive rates predicted from the dog curve (percentage points) |
|---|---:|---:|---:|---:|
| one grid | 62 | 50 | 0.134 | 9.4 |
| two grids | 17 | 18 | 0.946 | 5.5 |
| whole chamber | 8 | 14 | 0.497 | 2.9 |
| flotation slide | 18 | 26 | 0.590 | 3.6 |

### 5.2 Leave-one-level-out prediction (16 combinations, 128 cells)

| Model | Mean absolute error (percentage points) |
|---|---:|
| Two-parameter curve, level left out | 6.8 |
| One-parameter curve, level left out | 6.9 |
| Textbook Poisson (recovery 1), nothing fitted | 11.9 |
| Binomial sampling error alone (20 replicates) | 5.7 |

## 6. Confidence interval for EPG under different conditions

Exact coverage of the 95% interval for the mean count (sum over the count distribution, no simulation), over mean counts from 0.05 to 60.

| Interval | True count distribution | Minimum coverage | Mean coverage | Coverage at mean count 2 | at 10 | at 30 |
|---|---|---:|---:|---:|---:|---:|
| Poisson | Poisson | 0.950 | 0.971 | 0.983 | 0.975 | 0.956 |
| Poisson | negative binomial, k = 24 | 0.715 | 0.897 | 0.979 | 0.942 | 0.822 |
| Poisson | negative binomial, k = 4.4 | 0.396 | 0.740 | 0.960 | 0.797 | 0.528 |
| Poisson | negative binomial, k = 1.7 | 0.251 | 0.628 | 0.932 | 0.619 | 0.350 |
| Negative binomial, k = 24 | negative binomial, k = 24 | 0.951 | 0.969 | 0.979 | 0.955 | 0.955 |
| Negative binomial, k = 4.4 | negative binomial, k = 4.4 | 0.950 | 0.969 | 0.982 | 0.958 | 0.958 |
| Negative binomial, k = 1.7 | negative binomial, k = 1.7 | 0.950 | 0.970 | 0.977 | 0.976 | 0.958 |
| Negative binomial, k = 4.4 | negative binomial, k = 2 | 0.820 | 0.903 | 0.965 | 0.872 | 0.846 |
| Negative binomial, k = 4.4 | negative binomial, k = 10 | 0.981 | 0.993 | 0.990 | 0.990 | 0.995 |

Coverage of the true EPG when eggs are lost (Poisson counts, whole chamber): nominal interval = count x 15; corrected interval = count x 15 / recovery.

| True EPG | Recovery | Nominal interval covers true EPG | Corrected interval covers true EPG |
|---:|---:|---:|---:|
| 50 | 0.71 | 0.997 | 0.989 |
| 50 | 0.54 | 0.999 | 0.990 |
| 50 | 0.33 | 1.000 | 0.975 |
| 150 | 0.71 | 0.925 | 0.979 |
| 150 | 0.54 | 0.782 | 0.974 |
| 150 | 0.33 | 0.411 | 0.981 |
| 300 | 0.71 | 0.763 | 0.968 |
| 300 | 0.54 | 0.387 | 0.968 |
| 300 | 0.33 | 0.035 | 0.973 |

## 7. Limit-of-detection estimator in the published design (simulation)

8 levels, 20 replicates, 400 simulated studies per row, two-parameter curve fitted to each. Ratios are estimate / truth.

| True LOD50 | True slope | Median LOD50 ratio | LOD50 interval covers truth | Median LOD95 ratio | LOD95 interval covers truth | One-parameter fit: median LOD50 ratio | One-parameter fit: median LOD95 ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 0.8 | 1.00 | 0.940 | 0.99 | 0.960 | 1.25 | 0.87 |
| 60 | 0.6 | 0.98 | 0.948 | 0.95 | 0.945 | 1.36 | 0.51 |
| 160 | 0.9 | 1.02 | 0.948 | 0.99 | 0.963 | 1.01 | 0.86 |
| 12 | 1.3 | 1.07 | 0.968 | 0.95 | 0.958 | 0.81 | 1.14 |
| 40 | 1.0 | 1.01 | 0.948 | 0.98 | 0.948 | 1.00 | 1.00 |
