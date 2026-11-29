# Changelog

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
