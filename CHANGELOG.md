# Changelog

## 1.1.0 (unreleased)

- Herd results, aggregation model: the profile likelihood of the fraction of animals at or above a threshold is now searched over shape and prevalence, with the mean that gives the fixed fraction. Up to 1.0.1 the search was over shape and mean and started where no model gives a fraction above the estimate, so it stayed there and the upper limit ended too early; this caused the undercoverage of these intervals in small herds (0.909 to 0.959 at 30 animals in the 1.0.1 report).
- Aggregation-model intervals can be calibrated by a parametric bootstrap from the fitted model: the chi-square cutoff of each interval is replaced by the same quantile of the likelihood-ratio statistic in the bootstrap herds (never below the chi-square cutoff). On by default below 60 animals (`calibrate`, `n_boot=200`, `seed`; CLI `--calibrate-intervals`, `--no-calibrate-intervals`, `--n-boot`, `--seed`).
- Model check of the aggregation model (`model_check`): goodness-of-fit test of the counts in classes 0, 1, 2-3, 4-7, ... (deviance with a bootstrap p-value) and whether each estimate lies within the limits without assumptions; the CLI prints a warning when the model does not describe the herd.
- Faster negative binomial probabilities in the aggregation model (same values as scipy.stats.nbinom).
- Herd validation: coverage with chi-square and with calibrated cutoffs, and the size and power of the model check.
- Herd results, aggregation model: no longer stops with "expected a positive input" in herds with very few positive counts, where profiling the fraction above a threshold at 0 gave a zero mean (found on open pig data; regression test added).
- Sequential reading protocol (`mcmaster_epg.protocol`): two grids (factor 50), then the whole chamber (15), then a flotation slide (7). `SequentialProtocol` holds the three stages and the share p of the chamber's eggs on the grids (from the profiles or given); `sequential_epg` gives the EPG and an exact confidence interval from the record (stage, count), `protocol_lod` the LOD50 and LOD95 of the whole protocol; `stage_probabilities`, `protocol_detection`, `stage_detection`, `expected_recorded_epg`, `recorded_epg_bias` and `record_likelihood` give the underlying probabilities and the bias of `count x factor`; `check_record` and `reconstruct_record` recover the stage and count behind a stored value and flag implausible ones. The interval orders the records of all three stages by their estimate and is the hull of the EPG values at which both tail probabilities exceed the tail level (found on a grid of log EPG and refined by root finding): with known parameters its coverage is at least conf for every true EPG over all records, though not for each stage separately. With parameter ranges half of 1 - conf goes to the parameters, and the corners are consistent (a derived p is computed at each corner from its own grid and chamber recoveries; an explicit p stays fixed). Coverage study `validation/run_protocol_validation.py` (case `protocol` in `validation/helios.sbatch`; marginal and stage-conditional coverage and width with known parameters, with parameter ranges and with parameters drawn from the bootstrap, sensitivity to p, and the stored value `count x factor` with its plain interval) and its report `validation/PROTOCOL_REPORT.md` from a run with `SIM_SCALE=4`. No command line subcommand and no herd functions yet.
- External validation (`validation/literature/`): count model fitted to published spiked-sample summaries (Bosco 2018, Amadesi 2020, Grandi 2025), with a self-check of the summary-level fit, and herd analyses of open individual egg counts (pigs, lambs, horses).
- Three studies of the sequential-protocol intervals (validation only; the package is unchanged), with shared code in `validation/protocol_study_common.py`:
  - `validation/run_protocol_chain_validation.py`: the full chain with estimated profiles. Simulated spiking studies in the 2013 design are fitted as the built-in profiles are (bootstrap ranges included), the protocol is built with the derived p, and the coverage of `sequential_epg` and of alternative analyses (other tail levels and parameter ranges, a plug-in interval, Wilks intervals) is computed exactly, overall and by stage, with a decision rule fixed before the run. Report `validation/PROTOCOL_CHAIN_REPORT.md`.
  - `validation/run_protocol_p_validation.py`: the share p of the chamber's eggs in the two grids, estimated from the recovery ratio of the built-in profiles, from the grid positives among the chamber-positive fillings of the 2013 data and from the literature data, with bootstrap intervals, a recommended p and range for each combination, and the coverage of the protocol when p is uncertain. Report `validation/PROTOCOL_P_REPORT.md`.
  - `validation/run_protocol_interval_comparison.py`: the estimate-ordered exact interval of the package against Wilks, likelihood-ratio ordered and calibrated intervals, coverage by stage and width at equal or attained coverage, with and without parameter ranges. Report `validation/PROTOCOL_INTERVALS_REPORT.md`.
  - `validation/helios.sbatch`: cases `chain`, `pest` and `intervals`.
  - The reports come from Helios runs with `SIM_SCALE=4` and pass all their criteria: job 27075966 for the chain study, job 27082954 for the p study and the comparison. The chain job ran the scripts at commit efc417d; the later commits change only the likelihood-ratio functions of the shared module and the comparison script, which the chain study does not use, and its quick-mode report is byte-identical with the current scripts.
- README: the three studies in the validation section; the width factor of the protocol interval with parameter ranges is now given for 10 to 800 EPG, as in the `sequential_epg` docstring.
- Metadata: ORCID of Joanna Dąbrowska in `CITATION.cff` and `.zenodo.json`.

## 1.0.1

- Herd results: the profile-likelihood limits of the aggregation model no longer stop with a brentq error when the profile, refitted from warm starts, gives a different value at the same point on a second evaluation. Values are now computed once per point, the boundary is evaluated twice and the larger value kept, and the estimate is taken as inside the interval.
- Validation scripts: simulated data are drawn in the main process in the original order and only the estimation runs in parallel, in small chunks, so the results do not depend on the number of cores; they use every core of a Slurm job and `SIM_SCALE` may be fractional.
- `validation/helios.sbatch`: `VALIDATIONS` selects which validations run.
- Calibration and herd reports regenerated with four times more simulated studies and herds (`SIM_SCALE=4`); README updated with their numbers.

## 1.0.0

First public release.

- EPG with exact Poisson and negative binomial confidence limits, single or replicate readings, index-of-dispersion test.
- Raynaud factors, geometric factors for other set-ups, published empirical whole-chamber factors.
- Recovery-corrected EPG for the 16 validated combinations of Kochanowski et al. (2013).
- Detection curves and LOD50/LOD95 with profile-likelihood intervals, fitted to the published spiked samples.
- Replicate planning with recovery and between-sample dispersion.
- Herd results from one count per animal: mean EPG corrected for egg loss, fraction of animals at or above an EPG threshold without distributional assumptions and under the gamma aggregation model, prevalence, and the number of animals needed to find infection.
- Method profiles: built in (Kochanowski et al. 2013), entered by hand (recovery, dispersion and their intervals), or calibrated from one's own spiked samples with profile-likelihood intervals for recovery, dispersion and detection limits, checks of proportionality, overdispersion and the detection curve, and a report; saved as JSON with the calibration data.
- Factor from the variant, any multiplier, or the volume read with the mass of faeces and the volume of flotation solution.
- Command line: `epg`, `lod`, `plan`, `batch`, `herd`, `survey`, `calibrate`, `profile`.
- Validation scripts and reports: against the published tables, and by simulation for the herd results and the calibration.
