# Herd-level analyses of open individual egg counts (V7)

34 herd groups (at least 15 animals and one positive count), 2 method profiles, 1000 bootstrap herds for the model check; x1000c3s7b0n1, 48 s. Sources and licences: `data/herd_datasets.csv`.

Columns per threshold t: nominal = share of animals with count x factor >= t; free = assumption-free 95% limits of the fraction with true EPG >= t (`fraction_above`); model = estimate (95% CI) of the gamma aggregation model. GOF p = goodness-of-fit p-value of the aggregation model; check = `model_check.ok` (GOF p >= 0.05 and model estimates inside the free limits).

## Profile: nominal

| data set | parasite | group | n | pos | mean EPG (95% CI) | t=200: nominal / free / model | t=500: nominal / free / model | GOF p | check |
|---|---|---|---|---|---|---|---|---|---|
| D02 | Ascaris suum | F01 fatteners | 21 | 2 | 1 (0-1173) | 0 / 0-22 / 0 (0-9) | 0 / 0-22 / 0 (0-8) | 0.136 | ok |
| D02 | Ascaris suum | F02 fatteners | 30 | 11 | 10 (3-46) | 0 / 0-22 / 1 (0-9) | 0 / 0-16 / 0 (0-5) | 0.248 | ok |
| D02 | Ascaris suum | F03 piglets | 30 | 25 | 180 (83-502) | 27 / 5-52 / 21 (11-35) | 17 / 2-48 / 11 (4-24) | 0.001 | **not ok** |
| D02 | Ascaris suum | F04 piglets | 28 | 1 | 0 (0-5) | 0 / 0-17 / 0 (0-1) | 0 / 0-17 / 0 (0-0) | 0.639 | ok |
| D02 | Ascaris suum | F05 fatteners | 29 | 8 | 7 (2-64) | 3 / 0-23 / 1 (0-10) | 0 / 0-17 / 0 (0-6) | 0.001 | **not ok** |
| D02 | Ascaris suum | F07 fatteners | 30 | 26 | 744 (371-1834) | 40 / 16-74 / 42 (29-55) | 30 / 6-65 / 30 (19-43) | 0.086 | ok |
| D02 | Ascaris suum | F08 fatteners | 19 | 7 | 355 (71-10296) | 16 / 1-47 / 14 (5-32) | 11 / 0-47 / 10 (3-27) | 0.377 | ok |
| D02 | Ascaris suum | F09 fatteners | 29 | 27 | 466 (257-980) | 52 / 22-75 / 43 (30-57) | 41 / 14-72 / 27 (15-41) | 0.481 | ok |
| D02 | Ascaris suum | F09 piglets | 15 | 9 | 161 (52-962) | 33 / 5-74 / 26 (10-49) | 7 / 0-69 / 10 (2-31) | 0.132 | ok |
| D02 | Ascaris suum | F10 piglets | 30 | 1 | 0 (0-5) | 0 / 0-16 / 0 (0-1) | 0 / 0-16 / 0 (0-0) | 0.617 | ok |
| D02 | Ascaris suum | F13A fatteners | 21 | 13 | 43 (16-197) | 5 / 0-30 / 6 (1-22) | 5 / 0-30 / 1 (0-14) | 0.005 | **not ok** |
| D02 | Ascaris suum | F14 piglets | 21 | 7 | 200 (44-3985) | 24 / 3-54 / 19 (7-38) | 14 / 1-54 / 12 (3-30) | 0.328 | ok |
| D02 | Ascaris suum | F15 fatteners | 30 | 12 | 9 (3-37) | 3 / 0-22 / 0 (0-7) | 0 / 0-16 / 0 (0-3) | 0.101 | ok |
| D02 | Trichuris suis | F07 fatteners | 30 | 4 | 0 (0-4) | 0 / 0-16 / 0 (0-1) | 0 / 0-16 / 0 (0-0) | 0.289 | ok |
| D02 | Trichuris suis | F09 fatteners | 29 | 8 | 10 (3-84) | 0 / 0-23 / 1 (0-9) | 0 / 0-17 / 0 (0-6) | 0.051 | ok |
| D02 | Trichuris suis | F09 piglets | 15 | 1 | 0 (0-10) | 0 / 0-30 / 0 (0-1) | 0 / 0-30 / 0 (0-0) | 0.627 | ok |
| D02 | Trichuris suis | F13A fatteners | 21 | 13 | 14 (6-40) | 0 / 0-22 / 0 (0-7) | 0 / 0-22 / 0 (0-1) | 0.421 | ok |
| D02 | Trichuris suis | F14 piglets | 21 | 2 | 0 (0-17) | 0 / 0-22 / 0 (0-2) | 0 / 0-22 / 0 (0-1) | 0.143 | ok |
| D02 | strongyles (Oesophagostomum) | F03 piglets | 30 | 12 | 13 (5-56) | 3 / 0-22 / 1 (0-10) | 0 / 0-16 / 0 (0-5) | 0.075 | ok |
| D02 | strongyles (Oesophagostomum) | F04 piglets | 28 | 2 | 0 (0-0) | 0 / 0-17 / 0 (0-0) | 0 / 0-17 / 0 (0-0) | 0.555 | ok |
| D02 | strongyles (Oesophagostomum) | F05 fatteners | 29 | 26 | 50 (33-82) | 0 / 0-33 / 2 (0-9) | 0 / 0-17 / 0 (0-0) | 0.088 | ok |
| D02 | strongyles (Oesophagostomum) | F07 fatteners | 30 | 18 | 18 (8-46) | 3 / 0-22 / 1 (0-8) | 0 / 0-22 / 0 (0-2) | 0.287 | ok |
| D02 | strongyles (Oesophagostomum) | F08 fatteners | 19 | 10 | 4 (2-11) | 0 / 0-24 / 0 (0-0) | 0 / 0-24 / 0 (0-0) | 0.391 | ok |
| D02 | strongyles (Oesophagostomum) | F10 piglets | 30 | 14 | 39 (16-145) | 7 / 0-40 / 5 (1-15) | 0 / 0-27 / 0 (0-5) | 0.268 | ok |
| D02 | strongyles (Oesophagostomum) | F13A fatteners | 21 | 1 | 0 (0-7) | 0 / 0-22 / 0 (0-1) | 0 / 0-22 / 0 (0-0) | 0.600 | ok |
| D02 | strongyles (Oesophagostomum) | F13B adults | 16 | 4 | 1 (0-3) | 0 / 0-28 / 0 (0-0) | 0 / 0-28 / 0 (0-0) | 0.463 | ok |
| D02 | strongyles (Oesophagostomum) | F14 piglets | 21 | 21 | 228 (146-386) | 33 / 7-86 / 40 (25-57) | 10 / 0-59 / 12 (4-28) | 0.919 | ok |
| D05 | gastrointestinal nematodes | farm 1 | 36 | 34 | 1858 (1395-2542) | 94 / 74-100 / 93 (81-98) | 89 / 34-100 / 84 (71-93) | 0.030 | **not ok** |
| D05 | gastrointestinal nematodes | farm 2 | 28 | 28 | 5361 (4255-6873) | 100 / 83-100 / 100 (93-100) | 100 / 76-100 / 100 (93-100) | 0.762 | ok |
| D05 | gastrointestinal nematodes | farm 3 | 22 | 22 | 1818 (1339-2539) | 100 / 76-100 / 98 (89-100) | 91 / 38-100 / 90 (75-97) | 0.106 | ok |
| D05 | gastrointestinal nematodes | farm 4 | 45 | 45 | 5064 (4284-6040) | 100 / 89-100 / 100 (96-100) | 100 / 89-100 / 100 (96-100) | 0.372 | ok |
| D05 | gastrointestinal nematodes | farm 5 | 39 | 39 | 12613 (10316-15638) | 100 / 88-100 / 100 (95-100) | 100 / 82-100 / 100 (95-100) | 0.026 | **not ok** |
| D05 | gastrointestinal nematodes | farm 6 | 26 | 26 | 2623 (2106-3312) | 100 / 79-100 / 100 (93-100) | 96 / 63-100 / 99 (91-100) | 0.901 | ok |
| D13 | strongyles (cyathostomins) | all premises | 48 | 48 | 539 (424-698) | 71 / 39-100 / 76 (65-86) | 42 / 11-86 / 42 (31-54) | 0.173 | ok |

## Profile: recovery 0.8

| data set | parasite | group | n | pos | mean EPG (95% CI) | t=200: nominal / free / model | t=500: nominal / free / model | GOF p | check |
|---|---|---|---|---|---|---|---|---|---|
| D02 | Ascaris suum | F01 fatteners | 21 | 2 | 1 (0-1173) | 0 / 0-22 / 0 (0-10) | 0 / 0-22 / 0 (0-8) | 0.131 | ok |
| D02 | Ascaris suum | F02 fatteners | 30 | 11 | 10 (3-46) | 0 / 0-27 / 1 (0-10) | 0 / 0-16 / 0 (0-5) | 0.257 | ok |
| D02 | Ascaris suum | F03 piglets | 30 | 25 | 180 (83-502) | 27 / 7-52 / 24 (14-37) | 17 / 1-52 / 13 (5-26) | 0.001 | **not ok** |
| D02 | Ascaris suum | F04 piglets | 28 | 1 | 0 (0-5) | 0 / 0-17 / 0 (0-1) | 0 / 0-17 / 0 (0-0) | 0.618 | ok |
| D02 | Ascaris suum | F05 fatteners | 29 | 8 | 7 (2-64) | 3 / 0-23 / 1 (0-11) | 0 / 0-23 / 0 (0-7) | 0.001 | **not ok** |
| D02 | Ascaris suum | F07 fatteners | 30 | 26 | 744 (371-1834) | 40 / 18-74 / 44 (31-58) | 30 / 9-65 / 33 (21-46) | 0.077 | ok |
| D02 | Ascaris suum | F08 fatteners | 19 | 7 | 355 (71-10296) | 16 / 2-47 / 15 (5-33) | 11 / 0-47 / 11 (3-28) | 0.340 | ok |
| D02 | Ascaris suum | F09 fatteners | 29 | 27 | 466 (257-980) | 52 / 25-75 / 46 (33-60) | 41 / 19-75 / 31 (19-44) | 0.480 | ok |
| D02 | Ascaris suum | F09 piglets | 15 | 9 | 161 (52-962) | 33 / 9-74 / 30 (12-54) | 7 / 0-69 / 14 (3-35) | 0.125 | ok |
| D02 | Ascaris suum | F10 piglets | 30 | 1 | 0 (0-5) | 0 / 0-16 / 0 (0-1) | 0 / 0-16 / 0 (0-0) | 0.237 | ok |
| D02 | Ascaris suum | F13A fatteners | 21 | 13 | 43 (16-197) | 5 / 0-30 / 8 (1-25) | 5 / 0-30 / 2 (0-16) | 0.003 | **not ok** |
| D02 | Ascaris suum | F14 piglets | 21 | 7 | 200 (44-3985) | 24 / 6-54 / 21 (7-41) | 14 / 2-54 / 14 (4-33) | 0.318 | ok |
| D02 | Ascaris suum | F15 fatteners | 30 | 12 | 9 (3-37) | 3 / 0-22 / 1 (0-8) | 0 / 0-22 / 0 (0-3) | 0.105 | ok |
| D02 | Trichuris suis | F07 fatteners | 30 | 4 | 0 (0-4) | 0 / 0-16 / 0 (0-1) | 0 / 0-16 / 0 (0-0) | 0.261 | ok |
| D02 | Trichuris suis | F09 fatteners | 29 | 8 | 10 (3-84) | 0 / 0-23 / 1 (0-11) | 0 / 0-17 / 0 (0-7) | 0.048 | **not ok** |
| D02 | Trichuris suis | F09 piglets | 15 | 1 | 0 (0-10) | 0 / 0-30 / 0 (0-1) | 0 / 0-30 / 0 (0-1) | 0.651 | ok |
| D02 | Trichuris suis | F13A fatteners | 21 | 13 | 14 (6-40) | 0 / 0-22 / 0 (0-8) | 0 / 0-22 / 0 (0-2) | 0.390 | ok |
| D02 | Trichuris suis | F14 piglets | 21 | 2 | 0 (0-17) | 0 / 0-22 / 0 (0-2) | 0 / 0-22 / 0 (0-1) | 0.146 | ok |
| D02 | strongyles (Oesophagostomum) | F03 piglets | 30 | 12 | 13 (5-56) | 3 / 0-27 / 2 (0-11) | 0 / 0-22 / 0 (0-5) | 0.060 | ok |
| D02 | strongyles (Oesophagostomum) | F04 piglets | 28 | 2 | 0 (0-0) | 0 / 0-17 / 0 (0-0) | 0 / 0-17 / 0 (0-0) | 0.540 | ok |
| D02 | strongyles (Oesophagostomum) | F05 fatteners | 29 | 26 | 50 (33-82) | 0 / 0-45 / 4 (1-14) | 0 / 0-17 / 0 (0-1) | 0.094 | ok |
| D02 | strongyles (Oesophagostomum) | F07 fatteners | 30 | 18 | 18 (8-46) | 3 / 0-22 / 2 (0-10) | 0 / 0-22 / 0 (0-3) | 0.256 | ok |
| D02 | strongyles (Oesophagostomum) | F08 fatteners | 19 | 10 | 4 (2-11) | 0 / 0-24 / 0 (0-0) | 0 / 0-24 / 0 (0-0) | 0.397 | ok |
| D02 | strongyles (Oesophagostomum) | F10 piglets | 30 | 14 | 39 (16-145) | 7 / 0-40 / 7 (2-19) | 0 / 0-27 / 1 (0-7) | 0.283 | ok |
| D02 | strongyles (Oesophagostomum) | F13A fatteners | 21 | 1 | 0 (0-7) | 0 / 0-22 / 0 (0-1) | 0 / 0-22 / 0 (0-0) | 0.617 | ok |
| D02 | strongyles (Oesophagostomum) | F13B adults | 16 | 4 | 1 (0-3) | 0 / 0-28 / 0 (0-0) | 0 / 0-28 / 0 (0-0) | 0.485 | ok |
| D02 | strongyles (Oesophagostomum) | F14 piglets | 21 | 21 | 228 (146-386) | 33 / 10-89 / 47 (31-64) | 10 / 1-63 / 18 (7-35) | 0.908 | ok |
| D05 | gastrointestinal nematodes | farm 1 | 36 | 34 | 1858 (1395-2542) | 94 / 71-100 / 94 (83-99) | 89 / 46-100 / 87 (75-95) | 0.015 | **not ok** |
| D05 | gastrointestinal nematodes | farm 2 | 28 | 28 | 5361 (4255-6873) | 100 / 83-100 / 100 (93-100) | 100 / 76-100 / 100 (93-100) | 0.804 | ok |
| D05 | gastrointestinal nematodes | farm 3 | 22 | 22 | 1818 (1339-2539) | 100 / 74-100 / 99 (90-100) | 91 / 51-100 / 93 (80-99) | 0.101 | ok |
| D05 | gastrointestinal nematodes | farm 4 | 45 | 45 | 5064 (4284-6040) | 100 / 89-100 / 100 (96-100) | 100 / 89-100 / 100 (96-100) | 0.376 | ok |
| D05 | gastrointestinal nematodes | farm 5 | 39 | 39 | 12613 (10316-15638) | 100 / 88-100 / 100 (95-100) | 100 / 82-100 / 100 (95-100) | 0.043 | **not ok** |
| D05 | gastrointestinal nematodes | farm 6 | 26 | 26 | 2623 (2106-3312) | 100 / 77-100 / 100 (93-100) | 96 / 67-100 / 99 (92-100) | 0.887 | ok |
| D13 | strongyles (cyathostomins) | all premises | 48 | 48 | 539 (424-698) | 71 / 41-100 / 82 (71-90) | 42 / 18-87 / 52 (41-64) | 0.183 | ok |

## Summary

| profile | data set | herd groups | GOF rejected (p < 0.05) | model estimate outside free limits | model check ok | nominal share outside free limits (group x threshold) |
|---|---|---|---|---|---|---|
| nominal | D02 | 27 | 3 | 0 | 24 | 0 of 54 |
| nominal | D05 | 6 | 2 | 0 | 4 | 0 of 12 |
| nominal | D13 | 1 | 0 | 0 | 1 | 0 of 2 |
| recovery 0.8 | D02 | 27 | 4 | 0 | 23 | 0 of 54 |
| recovery 0.8 | D05 | 6 | 2 | 0 | 4 | 0 of 12 |
| recovery 0.8 | D13 | 1 | 0 | 0 | 1 | 0 of 2 |

If the gamma model described every herd, about 5% of groups would be rejected by chance. A nominal share outside the free limits means that counting error and egg loss alone move the share of animals above the threshold beyond what the raw data suggest.
