# Check of the summary-level fit (fit_summary.py)

1000 simulated data sets per case, 400 bootstrap replicates each; 192 processes on x1001c0s1b0n3, 344 s. Monte Carlo SE of a coverage near 0.95: 0.007.

| case | levels (EPG) | factor | recovery | k | n | SD reported | median bias of recovery | median difference from `calibrate` | 90% of abs. difference below | coverage, recovery 95% CI | coverage, k 95% CI | proportionality test: rejections at 0.05 | coverage, recovery calibrated profile interval | positives inside 95% PI |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| typical | 50, 100, 200, 400, 800 | 50 | 0.7 | 3.0 | 10 | yes | -0.004 | -0.003 | 0.077 | 0.939 | 0.926 | 0.052 | 0.949 | 0.989 |
| Poisson | 50, 100, 200, 400, 800 | 50 | 0.5 | inf | 10 | yes | -0.012 | -0.010 | 0.053 | 0.947 | 0.992 | 0.046 | 0.945 | 0.987 |
| few replicates | 50, 100, 200, 400, 800 | 50 | 0.9 | 8.0 | 5 | yes | -0.010 | -0.002 | 0.071 | 0.929 | 0.924 | 0.047 | 0.941 | 0.994 |
| low levels, strong dispersion | 15, 25, 50, 100, 200 | 15 | 0.3 | 2.0 | 20 | yes | -0.003 | -0.007 | 0.075 | 0.956 | 0.924 | 0.045 | 0.967 | 0.986 |
| no SD reported | 50, 100, 200, 400, 800 | 50 | 0.7 | 3.0 | 10 | no | -0.016 | -0.013 | 0.066 | 0.902 | 0.792 | 0.064 | 0.931 | nan |

Criteria: coverage of the recovery interval (percentile or calibrated) 0.93-0.97; proportionality-test rejections 0.03-0.07; positives inside the predictive interval at least 0.93. The k interval is reported for information (with k = inf, coverage means the upper limit is infinite).
