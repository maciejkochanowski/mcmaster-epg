# External validation on published spiked-sample data

13 data sets (study x matrix x egg source x reading), 2000 bootstrap replicates; x1000c3s7b0n1, 40 s. Data: `data/studies.csv`, `data/levels.csv` (numbers transcribed from the cited tables; counts = EPG / stated factor).

## 1. Recovery, dispersion and proportionality

| data set | factor | levels (EPG) | n | whole eggs? | recovery r (95% calibrated profile CI) | k (95% CI) | slope b (constant recovery: b = 1) | p, b = 1 |
|---|---|---|---|---|---|---|---|---|
| Amadesi2020_BE_chamber | 15 | 10, 50, 100, 200, 500 | 12 | no (off by 0.12) | 0.856 (0.791-0.927) | not estimable (means only; Poisson assumed) | 1.222 | 0.000 |
| Amadesi2020_BE_grid | 50 | 10, 50, 100, 200, 500 | 12 | yes | 0.889 (0.771-1.025) | not estimable (means only; Poisson assumed) | 1.176 | 0.094 |
| Amadesi2020_IT_chamber | 15 | 10, 50, 100, 200, 500 | 12 | yes, within rounding (off by 0.20) | 0.843 (0.778-0.913) | not estimable (means only; Poisson assumed) | 1.223 | 0.001 |
| Amadesi2020_IT_grid | 50 | 10, 50, 100, 200, 500 | 12 | yes | 0.897 (0.778-1.035) | not estimable (means only; Poisson assumed) | 1.163 | 0.120 |
| Bosco2018_hf_he_chamber | 15 | 10, 50, 200, 500 | 12 | yes | 0.903 (0.830-0.982) | inf (36.31-inf) | 1.124 | 0.054 |
| Bosco2018_hf_he_grid | 50 | 10, 50, 200, 500 | 12 | yes | 0.924 (0.797-1.074) | inf (10.92-inf) | 0.976 | 0.825 |
| Bosco2018_hf_se_chamber | 15 | 10, 50, 200, 500 | 12 | yes | 0.886 (0.816-0.962) | inf (36.39-inf) | 1.116 | 0.081 |
| Bosco2018_hf_se_grid | 50 | 10, 50, 200, 500 | 12 | yes | 0.908 (0.779-1.060) | inf (10.72-inf) | 1.014 | 0.897 |
| Bosco2018_sf_he_chamber | 15 | 10, 50, 200, 500 | 12 | yes | 0.830 (0.761-0.905) | inf (36.26-inf) | 1.076 | 0.270 |
| Bosco2018_sf_he_grid | 50 | 10, 50, 200, 500 | 12 | yes | 0.880 (0.753-1.029) | inf (10.52-inf) | 1.091 | 0.424 |
| Bosco2018_sf_se_chamber | 15 | 10, 50, 200, 500 | 12 | yes | 0.859 (0.788-0.936) | inf (36.75-inf) | 1.116 | 0.092 |
| Bosco2018_sf_se_grid | 50 | 10, 50, 200, 500 | 12 | yes | 0.922 (0.790-1.074) | inf (10.36-inf) | 1.186 | 0.115 |
| Grandi2025_B_mm | 50 | 150, 1500, 3000, 4500, 6000 | 6 | yes | 0.800 (0.604-0.998) | 3.38 (1.97-7.41) | 0.790 | 0.035 |

Proportionality not rejected (p >= 0.05) in 8 of 9 data sets with a dispersion estimate (criterion V1: at least 80%). Data sets with means only assume Poisson variation, so their intervals and tests are too optimistic if counts are overdispersed. Amadesi 2020 reports mean accuracy to 0.1%; where the implied total is not a whole number of eggs beyond that rounding, the reported accuracy may average replicates above the true value differently (folded accuracy).

## 2. Variance against the Poisson variance, per level

Under random sampling of eggs the variance of the counts cannot be much below the mean (Poisson). Index = variance / mean of the counts; p (low) and p (high) are the chi-square tails of (n - 1) x index for under- and overdispersion.

| data set | level | mean count | index | p (low) | p (high) |
|---|---|---|---|---|---|
| Bosco2018_hf_he_chamber | 10 | 0.50 | 0.91 | 0.469 | 0.531 |
| Bosco2018_hf_he_chamber | 50 | 2.33 | 0.42 | 0.0498 | 0.95 |
| Bosco2018_hf_he_chamber | 200 | 11.92 | 0.33 | 0.0198 | 0.98 |
| Bosco2018_hf_he_chamber | 500 | 32.08 | 0.22 **under** | 0.00389 | 0.996 |
| Bosco2018_hf_he_grid | 10 | 0.25 | 0.82 | 0.378 | 0.622 |
| Bosco2018_hf_he_grid | 50 | 1.08 | 0.75 | 0.308 | 0.692 |
| Bosco2018_hf_he_grid | 200 | 3.58 | 1.14 | 0.675 | 0.325 |
| Bosco2018_hf_he_grid | 500 | 9.58 | 0.22 **under** | 0.00345 | 0.997 |
| Bosco2018_hf_se_chamber | 10 | 0.42 | 0.64 | 0.2 | 0.8 |
| Bosco2018_hf_se_chamber | 50 | 3.00 | 0.73 | 0.287 | 0.713 |
| Bosco2018_hf_se_chamber | 200 | 10.42 | 0.88 | 0.441 | 0.559 |
| Bosco2018_hf_se_chamber | 500 | 31.83 | 0.26 **under** | 0.00707 | 0.993 |
| Bosco2018_hf_se_grid | 10 | 0.17 | 0.91 | 0.47 | 0.53 |
| Bosco2018_hf_se_grid | 50 | 1.17 | 0.75 | 0.312 | 0.688 |
| Bosco2018_hf_se_grid | 200 | 3.67 | 0.46 | 0.0733 | 0.927 |
| Bosco2018_hf_se_grid | 500 | 9.58 | 0.27 **under** | 0.00951 | 0.99 |
| Bosco2018_sf_he_chamber | 10 | 0.42 | 1.07 | 0.621 | 0.379 |
| Bosco2018_sf_he_chamber | 50 | 2.67 | 0.43 | 0.0574 | 0.943 |
| Bosco2018_sf_he_chamber | 200 | 11.17 | 0.34 | 0.0228 | 0.977 |
| Bosco2018_sf_he_chamber | 500 | 28.83 | 0.46 | 0.0714 | 0.929 |
| Bosco2018_sf_he_grid | 10 | 0.17 | 0.91 | 0.47 | 0.53 |
| Bosco2018_sf_he_grid | 50 | 0.83 | 0.62 | 0.185 | 0.815 |
| Bosco2018_sf_he_grid | 200 | 3.58 | 0.48 | 0.0831 | 0.917 |
| Bosco2018_sf_he_grid | 500 | 9.75 | 0.19 **under** | 0.00179 | 0.998 |
| Bosco2018_sf_se_chamber | 10 | 0.42 | 0.64 | 0.2 | 0.8 |
| Bosco2018_sf_se_chamber | 50 | 2.42 | 1.31 | 0.791 | 0.209 |
| Bosco2018_sf_se_chamber | 200 | 10.92 | 0.94 | 0.5 | 0.5 |
| Bosco2018_sf_se_chamber | 500 | 30.25 | 0.57 | 0.147 | 0.853 |
| Bosco2018_sf_se_grid | 10 | 0.08 | 1.00 | 0.556 | 0.444 |
| Bosco2018_sf_se_grid | 50 | 0.83 | 1.05 | 0.605 | 0.395 |
| Bosco2018_sf_se_grid | 200 | 3.50 | 0.34 | 0.0225 | 0.978 |
| Bosco2018_sf_se_grid | 500 | 10.42 | 0.53 | 0.117 | 0.883 |
| Grandi2025_B_mm | 150 | 2.50 | 7.46 **over** | 1 | 5.16e-07 |
| Grandi2025_B_mm | 1500 | 24.16 | 9.04 **over** | 1 | 1.32e-08 |
| Grandi2025_B_mm | 3000 | 44.84 | 22.64 **over** | 1 | 8.68e-23 |
| Grandi2025_B_mm | 4500 | 64.66 | 7.54 **over** | 1 | 4.34e-07 |
| Grandi2025_B_mm | 6000 | 86.16 | 14.28 **over** | 1 | 5.2e-14 |

Levels with significant underdispersion (p (low) < 0.01): 5, in 5 data sets. Underdispersion cannot arise from random sampling of eggs; it points to replicates that are not independent fillings, or to reported SDs that are not SDs of single counts. The count model then falls back to Poisson (k = inf), which is conservative.

## 3. Two grids against the whole chamber in the same laboratory

| pair | r, two grids (f = 50) | r, whole chamber (f = 15) | ratio | k, grids | k, chamber |
|---|---|---|---|---|---|
| Amadesi2020_BE | 0.889 (0.771-1.025) | 0.856 (0.791-0.927) | 0.96 | - | - |
| Amadesi2020_IT | 0.897 (0.778-1.035) | 0.843 (0.778-0.913) | 0.94 | - | - |
| Bosco2018_hf_he | 0.924 (0.797-1.074) | 0.903 (0.830-0.982) | 0.98 | inf | inf |
| Bosco2018_hf_se | 0.908 (0.779-1.060) | 0.886 (0.816-0.962) | 0.98 | inf | inf |
| Bosco2018_sf_he | 0.880 (0.753-1.029) | 0.830 (0.761-0.905) | 0.94 | inf | inf |
| Bosco2018_sf_se | 0.922 (0.790-1.074) | 0.859 (0.788-0.936) | 0.93 | inf | inf |

For comparison, Kochanowski et al. 2013 (built-in profiles, *A. suum*/pig): two grids r = 1.008, whole chamber r = 0.740 (ratio 0.73).

## 4. Share of the chamber's eggs in the two grids (same fillings)

| pair | eggs in grids / eggs in chamber, by level | pooled share p (95% CI) | geometric share | 2013 profiles |
|---|---|---|---|---|
| Amadesi2020_BE | 10: 0/2, 50: 7/17, 100: 21/55, 200: 42/141, 500: 114/368 | 0.316 (0.278-0.355) | 0.30 | 0.32-0.41 |
| Amadesi2020_IT | 10: 0/3, 50: 8/16, 100: 21/55, 200: 42/135, 500: 115/365 | 0.324 (0.286-0.364) | 0.30 | 0.32-0.41 |

Valid only if the grids were read on the same fillings as the whole chamber (stated for 2013; inferred, not stated, for Amadesi 2020).
