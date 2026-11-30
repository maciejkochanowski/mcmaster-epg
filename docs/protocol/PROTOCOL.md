# Eggs per gram by the McMaster method with exact confidence limits, correction for egg loss and herd-level estimation: a laboratory and computational protocol

[Software DOI 10.5281/zenodo.24662026](https://doi.org/10.5281/zenodo.24662026) | [PyPI: mcmaster-epg 1.1.0](https://pypi.org/project/mcmaster-epg/) | Protocol version 1.0 | Licence of the text: CC BY 4.0 | [Web version](https://maciejkochanowski.github.io/mcmaster-epg/protocol.html)

- **Maciej Kochanowski** ([ORCID 0000-0002-9982-3028](https://orcid.org/0000-0002-9982-3028)), Department of Bacteriology and Bacterial Animal Diseases, National Veterinary Research Institute, 57 Partyzantów Avenue, 24-100 Puławy, Poland; corresponding author
- **Joanna Dąbrowska** ([ORCID 0000-0003-2249-9829](https://orcid.org/0000-0003-2249-9829)), Department of Virology and Viral Diseases of Animals, National Veterinary Research Institute, 57 Partyzantów Avenue, 24-100 Puławy, Poland

Tested with Python 3.14.2, NumPy 2.3.5, SciPy 1.17.0 and mcmaster-epg 1.1.0. Protocol text and figures: CC BY 4.0. Software: MIT licence.

> [!NOTE]
> **Cite this protocol:** Kochanowski M, Dąbrowska J (2026). Eggs per gram by the McMaster method with exact confidence limits, correction for egg loss and herd-level estimation: a laboratory and computational protocol. Version 1.0, for mcmaster-epg 1.1.0. protocols.io. DOI: \[to be assigned on publication\]
>
> **Cite the software:** Kochanowski M, Dąbrowska J. mcmaster-epg, version 1.1.0. Zenodo; 2026. https://doi.org/10.5281/zenodo.24662026 (concept DOI, resolves to the latest version)

## Contents

- [Abstract](#abstract)
- [1. Guidelines](#1-guidelines)
  - [GL1. Scope and audience](#gl1-scope-and-audience)
  - [GL2. Principle](#gl2-principle)
  - [GL3. Definitions](#gl3-definitions)
  - [GL4. Counting variants](#gl4-counting-variants)
  - [GL5. Built-in method profiles](#gl5-built-in-method-profiles)
  - [GL6. Statistical basis](#gl6-statistical-basis)
  - [GL7. Assumptions](#gl7-assumptions)
  - [GL8. Limitations](#gl8-limitations)
  - [GL9. Validation at a glance](#gl9-validation-at-a-glance)
  - [GL10. Licence and reuse](#gl10-licence-and-reuse)
- [2. Materials](#2-materials)
- [3. Safety warnings](#3-safety-warnings)
- [4. Before start](#4-before-start)
- [5. Decision guide](#5-decision-guide)
- [A. Sample preparation and counting](#a-sample-preparation-and-counting)
  - [A1. Prepare the suspension](#a1-prepare-the-suspension)
  - [A2. Fill the chamber and wait](#a2-fill-the-chamber-and-wait)
  - [A3. Count the eggs in one counting variant](#a3-count-the-eggs-in-one-counting-variant)
  - [A4. Read a flotation slide (optional variant)](#a4-read-a-flotation-slide-optional-variant)
  - [A5. Record the stage and the raw count](#a5-record-the-stage-and-the-raw-count)
  - [A6. Prepare replicates independently](#a6-prepare-replicates-independently)
- [B. Choose the method profile](#b-choose-the-method-profile)
  - [B1. Use a built-in profile](#b1-use-a-built-in-profile)
  - [B2. Enter parameters from a publication](#b2-enter-parameters-from-a-publication)
  - [B3. Calibrate from spiked samples](#b3-calibrate-from-spiked-samples)
  - [B4. Use and share the profile](#b4-use-and-share-the-profile)
- [C. Single samples](#c-single-samples)
  - [C1. EPG with exact confidence limits](#c1-epg-with-exact-confidence-limits)
  - [C2. Correct for egg loss](#c2-correct-for-egg-loss)
  - [C3. Combine replicate readings](#c3-combine-replicate-readings)
  - [C4. Interpret a result near the limit of detection](#c4-interpret-a-result-near-the-limit-of-detection)
  - [C5. Analyse many samples](#c5-analyse-many-samples)
- [D. Detection limits and replicate planning](#d-detection-limits-and-replicate-planning)
  - [D1. Determine LOD50 and LOD95](#d1-determine-lod50-and-lod95)
  - [D2. Plan replicates for a target precision](#d2-plan-replicates-for-a-target-precision)
- [E. Sequential reading protocol](#e-sequential-reading-protocol)
  - [E1. Read in stages and record the stage](#e1-read-in-stages-and-record-the-stage)
  - [E2. Estimate EPG and its exact interval from the record](#e2-estimate-epg-and-its-exact-interval-from-the-record)
  - [E3. Describe the detection of the whole protocol](#e3-describe-the-detection-of-the-whole-protocol)
  - [E4. Assess stored values: bias and record checks](#e4-assess-stored-values-bias-and-record-checks)
  - [E5. State p and test its influence](#e5-state-p-and-test-its-influence)
- [F. Herds](#f-herds)
  - [F1. Prepare one count per animal](#f1-prepare-one-count-per-animal)
  - [F2. Run the herd analysis](#f2-run-the-herd-analysis)
  - [F3. Read the herd output](#f3-read-the-herd-output)
  - [F4. Check the model and the warnings](#f4-check-the-model-and-the-warnings)
  - [F5. Determine the survey size](#f5-determine-the-survey-size)
- [G. Reporting and citing](#g-reporting-and-citing)
  - [G1. Export the results](#g1-export-the-results)
  - [G2. Record what is needed to reproduce the result](#g2-record-what-is-needed-to-reproduce-the-result)
  - [G3. Cite the software, the method and the protocol](#g3-cite-the-software-the-method-and-the-protocol)
- [6. Anticipated results](#6-anticipated-results)
- [7. Troubleshooting](#7-troubleshooting)
- [8. References](#8-references)
- [9. Keywords](#9-keywords)
- [10. Changelog of the protocol](#10-changelog-of-the-protocol)
- [Appendix. Sources of the stated values](#appendix-sources-of-the-stated-values)

## Abstract

The McMaster method estimates the number of helminth eggs per gram of faeces (EPG) from the eggs counted in a known volume of a flotation suspension. In routine use the count is multiplied by a fixed factor, which assumes that every egg of the sample is counted and states no uncertainty. This protocol joins the laboratory procedure of Raynaud's modification, as validated with spiked dog and pig faeces by Kochanowski et al. (2013), to the open-source package mcmaster-epg. A method profile records the multiplication factor, the recovery of eggs and the dispersion of counts between samples. From it the package gives exact confidence limits, EPG corrected for egg loss, the EPG detected in 50% and 95% of examinations (LOD50, LOD95), the number of replicate preparations for a target precision, an exact interval for a sequential reading of grids, whole chamber and flotation slide, herd-level estimates from one count per animal, and survey size. Profiles are built in for the validated combinations, entered from a publication or calibrated from one's own spiked samples. The package runs as a command-line tool, a Python library and a browser application without installation; its procedures were checked against the published spiking study and by simulation. The built-in profiles come from one laboratory and one chamber type.

## 1. Guidelines

### GL1. Scope and audience

This protocol is intended for veterinary parasitology laboratories, researchers and teachers who count nematode eggs in faeces by the McMaster method and need each result with a stated uncertainty. It describes (i) the preparation and reading of a sample in Raynaud's modification as used in the validation study of Kochanowski et al. [\[1\]](#8-references); (ii) the choice or construction of a method profile; (iii) the analysis of single samples, replicate preparations, a sequential reading protocol and herds with mcmaster-epg [\[2\]](#8-references); and (iv) the reporting of results.

The protocol does not cover the identification of eggs, faecal egg count reduction tests or hierarchical models; for these the package supplies the raw count and the correction factor that dedicated tools expect (step G1). Laboratory values are given only where the reference study or the package states them. Every other laboratory detail is marked *follow your laboratory SOP; not specified by the package or the reference study*.

### GL2. Principle

**From count to EPG.** A McMaster examination counts the eggs that float in a defined part of a counting chamber filled with a suspension of faeces in a flotation solution of known dilution. The multiplication factor converts the count into EPG. With a mass m of faeces suspended in a volume V of flotation solution and a volume v read, the geometric factor is f = (m + V) / (m × v); the package assumes, as the nominal factors do, that one gram of faeces adds one millilitre to the suspension. The McMaster method of Gordon and Whitlock [\[3\]](#8-references), in Raynaud's modification [\[4\]](#8-references) suspends 2 g of faeces in 28 ml of saturated magnesium sulphate solution (MgSO<sub>4</sub>) and uses the nominal factors 100, 50, 15, 7 for one grid, two grids, the whole chamber and the flotation slide, respectively.

**Why the count is not the EPG.** Three sources of error separate the two. *Counting error*: eggs are discrete, so even a perfectly mixed suspension gives counts that scatter around their mean (Poisson variation). *Egg loss*: not every egg of the sample reaches the counted volume and is seen; in spiked samples the share recovered depended on the egg type and on the part of the preparation read [\[1\]](#8-references). *Between-sample variation*: independently prepared portions of one sample differ more than counting error explains. The nominal product count × factor ignores the last two and carries no statement of uncertainty.

**What the software adds.** mcmaster-epg describes a procedure by a method profile (factor, recovery, dispersion and their uncertainty) and treats a count as negative binomial with mean recovery × EPG / factor. From this single count model it derives exact confidence limits, the EPG corrected for egg loss, limits of detection, the number of replicates for a target precision, the interval of a sequential reading record, herd-level quantities and survey size. [Figure 1](#figure-1) shows how the laboratory and computational steps of this protocol connect.

<a id="figure-1"></a>

![Flow diagram in three lanes, bench, software and report, connecting the steps of this protocol from sample preparation to citation.](figures/fig01-workflow.svg)

**Figure 1.** *Workflow from sample to report.* Bench steps (Section A) produce a record of the counting variant or stage and the raw count. Software steps choose a method profile (built in, entered or calibrated; Section B) and a task (Sections C to F). Report steps export and cite the result (Section G). Labels refer to the steps of this protocol.

### GL3. Definitions

Terms are used in the following sense throughout the protocol, the package and its output.

- **Eggs per gram (EPG)**: Number of eggs of a parasite per gram of faeces of the sample: the quantity this protocol estimates. *Nominal EPG* is count × nominal factor; *corrected EPG* accounts for egg loss.
- **Suspension**: Faeces mixed with flotation solution. In Raynaud's modification 2 g of faeces and 28 ml of saturated magnesium sulphate solution (MgSO<sub>4</sub>) give 30 ml, that is 15 ml per gram of faeces.
- **McMaster chamber**: The counting slide of the reference study is the FiBL McMaster chamber: the chamber has two halves, left and right; each half (24 mm × 21 mm) carries one engraved grid of 10 mm × 10 mm and the field of that half outside the grid. One grid is the engraved grid of one half; two grids are the engraved grids of both halves; the whole chamber is every field of both halves, inside and outside the grids. The whole chamber holds 1.5 ml [\[1\]](#8-references). Chambers of other makes differ in size and volume; the built-in profiles describe this chamber only.
- **Counting variant**: The part of the preparation that is read: *one grid*, *two grids*, *whole chamber* or *flotation slide* (package values `one_grid`, `two_grids`, `whole_chamber`, `flotation_slide`; see [Table 1](#table-1) in [GL4](#gl4-counting-variants) and [Fig. 2](#figure-2)).
- **Flotation slide**: The cover slip placed on a 14 ml tube filled with the suspension to a convex meniscus, read after 20 min. It is a separate preparation of the suspension, not a part of the chamber.
- **Volume read**: The volume of suspension whose eggs are counted. The nominal factors imply 0.15 ml for one grid, 0.30 ml for two grids and 1.0 ml for the whole chamber.
- **Multiplication factor (f)**: The EPG represented by one egg counted. *Nominal factor*: Raynaud's factors 100, 50, 15, 7. *Geometric factor*: (faeces mass + flotation volume) / (faeces mass × volume read). *Empirical whole-chamber factor*: 1/slope of the regression of eggs counted on eggs added in spiked samples, 46 (*T. canis*), 28 (*Trichuris* spp.), 21 (*A. suum*) [\[1\]](#8-references).
- **Count, reading, replicate**: A *count* is the number of eggs seen in one *reading* of the chosen part of the preparation. A *replicate* is a reading of an independently prepared portion of the same sample (new portion, new suspension, new filling), not a second reading of the same filling.
- **Recovery (r) and egg loss**: Recovery is the expected share of the eggs of the sample that are counted, relative to the nominal factor: the mean count is r × EPG / f. Egg loss is 1 − r. Being relative to the nominal factor, r can exceed 1.
- **Corrected EPG**: The count multiplied by a factor corrected for egg loss. For the whole chamber of a built-in combination the package uses the published empirical factor; otherwise the nominal factor divided by the recovery of the count model. The output field `correction_source` names which.
- **Dispersion (k)**: Variation between independently prepared samples beyond counting error, in the negative binomial count model with variance = mean + mean<sup>2</sup>/k. k = ∞ (`inf`) means Poisson counts; a small k means large variation between preparations.
- **Method profile**: The description of one procedure that every calculation uses: factor, recovery, k, their uncertainty ranges and, where available, the spiked-sample data. A profile is *built in* (Kochanowski et al. 2013), *entered* by hand from a publication or *calibrated* from one's own spiked samples, and can be saved as a JSON file.
- **Nominal method**: The analysis without a profile: no egg loss (r = 1) and Poisson counts. It overestimates detection.
- **Positive sample**: A reading with at least one egg counted. The package assumes that there are no false positives.
- **LOD50 and LOD95**: The EPG detected (count ≥ 1) in 50% and in 95% of single examinations. Under the count model LOD<sub>p</sub> = f × m<sub>p</sub>(k) / r, where m<sub>p</sub>(k) is the mean count at which P(count ≥ 1) = p. The *published LOD* of the reference study is a different quantity: the lowest spiking level at which eggs were found in at least half of the replicates of that level.
- **Quantitative range**: The range of spiking levels on which a published whole-chamber regression was fitted; the output field `within_quantitative_range` states whether a corrected EPG lies inside it.
- **Apparent prevalence**: The share of examined animals with a positive count, with an exact binomial confidence interval.
- **Fraction at or above a threshold**: The share of animals whose true EPG is at or above an EPG threshold t, for example a treatment threshold. It is estimated by limits without distributional assumptions and under the gamma aggregation model.
- **Aggregation model**: The usual model of uneven parasite burdens: a fraction of the animals is infected and their EPG follows a gamma distribution, so counts between animals are negative binomial. Its shape parameter measures aggregation.
- **Sequential reading protocol**: Reading in up to three stages, two grids, the whole chamber of the same filling and a flotation slide, stopping at the first stage with eggs. The record is the stage and the count.
- **Share p**: In the sequential protocol, the share of the eggs of one chamber filling that lie on the two grids.
- **Confidence level; exact interval**: The confidence level (conf; 0.95 unless changed) is the intended coverage of an interval. An interval is *exact* when, under the count model with known parameters, its coverage is at least conf for every true EPG; it is obtained by inverting the count distribution, not by a normal approximation. For the sequential protocol the guarantee holds over all records together, not for each stage separately.

### GL4. Counting variants

The counting variants of Raynaud's modification as used by Kochanowski et al. [\[1\]](#8-references) and implemented in the package ([Fig. 2](#figure-2)). The variant fixes the nominal factor and selects the method profile.

<a id="table-1"></a>

**Table 1.** Counting variants.

| Variant (package value) | Part of the preparation read | Volume read implied by the nominal factor | Nominal factor | Published LOD (eggs/g), *T. canis*, dog | Published LOD (eggs/g), *Trichuris* spp., dog | Published LOD (eggs/g), *A. suum*, dog | Published LOD (eggs/g), *A. suum*, pig |
|---|---|---|---|---|---|---|---|
| One grid (`one_grid`) | the engraved grid of one half of the chamber | 0.15 ml | 100 | 250 | 100 | 100 | 50 |
| Two grids (`two_grids`) | the engraved grids of both halves | 0.30 ml | 50 | 100 | 50 | 25 | 25 |
| Whole chamber (`whole_chamber`) | every field of both halves, inside and outside the grids | 1.0 ml; the chamber holds 1.5 ml | 15 | 25 | 15 | 15 | 15 |
| Flotation slide (`flotation_slide`) | the cover slip of the 14 ml flotation tube, a separate preparation | not defined by a volume | 7 | 25 | 100 | 25 | 25 |

*Notes to the table:*

1. Whole chamber: the nominal factor 15 implies 1.0 ml read, although the chamber holds 1.5 ml (geometric factor 10). The spiked samples fit the nominal factor better than the geometric one, and the package keeps the nominal factor.
2. Flotation slide: the nominal factor 7 underestimates the EPG about five- to nine-fold in the spiked samples (effective factor 38 to 65); report the corrected EPG for this variant (step C2).
3. Published LOD: Table 4 of Kochanowski et al. (2013) [\[1\]](#8-references), read from the grid of spiking levels (15, 25, 50, 100, 150, 200, 250, 300 eggs/g; 20 replicates). It is not expected to equal the fitted LOD50 of the package.

### GL5. Built-in method profiles

The package holds one profile for each counting variant and each of the four combinations of egg type and faeces of the reference study: *Toxocara canis*, *Trichuris* spp. and *Ascaris suum* in dog faeces, and *A. suum* in pig faeces. The profiles were fitted to the published summary tables of the spiking study (levels 15, 25, 50, 100, 150, 200, 250, 300 eggs/g; 20 replicates; eggs added to dog and pig faeces free of eggs); [GL8](#gl8-limitations) states what this basis does not cover, in particular for *Trichuris* spp. The table below is built from the output of `mcmaster-epg profile` for every combination (examples E10a to E10p): the nominal factor, the recovery with its 95% range, the dispersion k with its 95% range ("none (Poisson)" when no overdispersion was found), and LOD50 and LOD95 with their intervals.

**Table 2.** Built-in method profiles, as printed by `mcmaster-epg profile` (examples E10a to E10p).

| Parasite | Faeces | Variant | Factor | Recovery (95% range) | Dispersion k (95% range) | LOD50, EPG (95% CI) | LOD95, EPG (95% CI) |
|---|---|---|---|---|---|---|---|
| *Toxocara canis* | dog | one grid | 100 | 0.436 (0.344 to 0.533) | 12.8 (1.82 to inf) | 163.0 (121.5 to 231.6) | 883.3 (506.7 to 2807.1) |
| *Toxocara canis* | dog | two grids | 50 | 0.423 (0.354 to 0.494) | 7.85 (2.34 to inf) | 64.2 (41.7 to 88.4) | 430.7 (290.4 to 865.0) |
| *Toxocara canis* | dog | whole chamber | 15 | 0.396 (0.347 to 0.443) | 4.36 (2.62 to 10.1) | 25.1 (14.2 to 37.2) | 154.2 (111.0 to 240.0) |
| *Toxocara canis* | dog | flotation slide | 7 | 0.161 (0.135 to 0.187) | 1.72 (1.14 to 2.97) | 32.7 (17.8 to 49.4) | 266.6 (185.4 to 475.8) |
| *Trichuris* spp. | dog | one grid | 100 | 0.804 (0.696 to 0.928) | none (Poisson) (4.57 to inf) | 58.0 (37.7 to 79.7) | 359.5 (249.6 to 667.7) |
| *Trichuris* spp. | dog | two grids | 50 | 0.805 (0.718 to 0.889) | 17.8 (5.28 to inf) | 31.3 (16.2 to 48.0) | 277.3 (186.9 to 539.2) |
| *Trichuris* spp. | dog | whole chamber | 15 | 0.7 (0.648 to 0.753) | 24.5 (11 to inf) | 10.9 (3.4 to 16.7) | 39.0 (27.2 to 73.8) |
| *Trichuris* spp. | dog | flotation slide | 7 | 0.108 (0.0913 to 0.123) | 3.56 (1.87 to 11.1) | 31.1 (15.3 to 48.4) | 303.7 (198.2 to 650.3) |
| *Ascaris suum* | dog | one grid | 100 | 0.986 (0.822 to 1.14) | 4 (1.86 to 156) | 61.9 (35.8 to 90.4) | 651.3 (376.5 to 2008.5) |
| *Ascaris suum* | dog | two grids | 50 | 0.988 (0.852 to 1.11) | 5.01 (2.71 to 23.3) | 17.1 (5.7 to 31.3) | 267.0 (167.5 to 626.7) |
| *Ascaris suum* | dog | whole chamber | 15 | 0.724 (0.67 to 0.777) | 24.1 (10.5 to inf) | 7.7 (1.5 to 14.5) | 45.0 (29.8 to 84.5) |
| *Ascaris suum* | dog | flotation slide | 7 | 0.186 (0.163 to 0.209) | 4.07 (2.46 to 8.97) | 18.2 (8.2 to 29.4) | 146.6 (100.9 to 249.8) |
| *Ascaris suum* | pig | one grid | 100 | 1.03 (0.881 to 1.18) | 5.52 (2.19 to inf) | 50.4 (31.9 to 70.3) | 319.6 (226.8 to 557.3) |
| *Ascaris suum* | pig | two grids | 50 | 1.01 (0.882 to 1.14) | 5.84 (3.17 to 29.1) | 18.0 (6.7 to 31.7) | 233.8 (152.3 to 483.8) |
| *Ascaris suum* | pig | whole chamber | 15 | 0.74 (0.697 to 0.796) | none (Poisson) (31.3 to inf) | 13.5 (6.2 to 18.6) | 37.8 (27.4 to 68.3) |
| *Ascaris suum* | pig | flotation slide | 7 | 0.182 (0.162 to 0.202) | 6.91 (3.74 to 29.4) | 25.7 (15.2 to 37.0) | 133.8 (96.2 to 205.8) |

*Notes to the table:*

1. The built-in profiles describe one laboratory, one chamber type (FiBL), three egg types and dog and pig faeces. For any other procedure enter or calibrate a profile (Section B).
2. Values as printed by `mcmaster-epg profile`: recovery and k to three significant digits, LOD50 and LOD95 to one decimal. *none (Poisson)*: no overdispersion was found, so k is infinite; *inf*: the 95% range of k has no upper limit.
3. The tables of Kochanowski et al. (2013) name the species *Trichuris ovis*; the title of the paper refers to *Trichuris* species. This protocol writes *Trichuris* spp.; the command-line value is `trichuris`. On the origin of these eggs and its consequence for the profiles, see [GL8](#gl8-limitations).

### GL6. Statistical basis

Each procedure below is described as implemented in mcmaster-epg [\[2\]](#8-references); the package README (section "Methods") gives the full account.

**Nominal EPG and the exact Poisson interval.** The nominal EPG is the count times the factor. Its interval is the exact (Garwood) Poisson interval of the count, scaled by the factor. It covers counting error only and makes no correction for egg loss.

**Negative binomial interval.** When the profile has a finite dispersion k (variance = mean + mean<sup>2</sup>/k), the interval of the corrected EPG is obtained by exact inversion of the negative binomial distribution, so it includes the variation between preparations. Replicate readings of one sample are pooled. The Poisson interval is too narrow when samples differ more than counting error explains.

**Index of dispersion.** For two or more readings of one sample the package reports the Poisson index of dispersion and its p-value [\[5\]](#8-references). A small p means that the readings vary more than counting error explains and that the Poisson interval is too narrow.

**Count model.** Counts are negative binomial with mean recovery × EPG / factor and dispersion k (Poisson when k is infinite). For the built-in profiles the model was fitted to the published mean and standard deviation of ln(count + 1) [\[1\]](#8-references).

**Calibration.** Counts of spiked samples are fitted by maximum likelihood. Recovery, k and the limits of detection receive profile-likelihood intervals, the other parameter profiled out; the parameter ranges that the herd calculations need are stored in the profile together with the calibration data. Proportionality of the mean count to the level is tested against log mean = a + b log level (likelihood ratio, b = 1), overdispersion against Poisson counts (likelihood ratio, half the chi-square tail at the boundary). Entered 95% intervals are converted to other levels assuming a normal distribution of the logarithm of the parameter.

**Limits of detection.** LOD<sub>p</sub> = f × m<sub>p</sub>(k) / r, with m<sub>p</sub>(k) the mean count at which P(count ≥ 1) = p. Calibrated profiles take the limits from the count model fitted to the raw counts (profile likelihood); built-in profiles from the detection curve fitted to the published share of positive spiked samples; entered profiles from the count model with the entered recovery and k. Without a profile, `lod` gives the Poisson limit of the nominal method, which is lower than the observed one.

**Detection curve.** POD = 1 − exp(−ln 2 × (EPG / LOD50)<sup>slope</sup>), fitted by binomial maximum likelihood with profile-likelihood intervals. Slope 1 is the complementary log-log model of Wilrich and Wilrich [\[6\]](#8-references); the spiked samples require a slope below 1 in most combinations. In a calibration the curve is fitted to the share of positive samples only and is reported as an independent check, with a parametric-bootstrap goodness-of-fit test.

**Herd limits without assumptions.** For a count c let q<sub>c</sub> be the fraction of animals with a count of at least c and s<sub>c</sub> the probability of such a count at the threshold EPG t. Because this probability rises with EPG, for every distribution of EPG among the animals the fraction at or above t lies between (q<sub>c</sub> − s<sub>c</sub>)/(1 − s<sub>c</sub>) and q<sub>c</sub>/s<sub>c</sub>. The package combines several counts c, chosen from the design and not from the data, with exact binomial intervals for their q<sub>c</sub> under a Bonferroni split, and solves a linear programme over all distributions of EPG consistent with them. Uncertainty of recovery and k enters through bootstrap percentiles; half of 1 − conf goes to the herd data and half to the parameters.

**Gamma aggregation model.** A fraction of the animals is infected and their EPG follows a gamma distribution with free shape and mean; counts follow the count model of the profile. The model is fitted by maximum likelihood with profile-likelihood intervals, which in small herds are calibrated by a parametric bootstrap (200 bootstrap herds below 60 animals). A goodness-of-fit test (deviance of the counts in classes, with a p-value from the same bootstrap herds) checks the model in every herd.

**Survey size.** Every animal at or above t is positive with probability at least s<sub>1</sub>(t), taken at the least favourable end of the 95% parameter range. Then n = ln(1 − conf) / ln(1 − fraction × s<sub>1</sub>(t)) animals give at least one positive with probability conf, whatever the other animals carry.

**Replicate planning.** The coefficient of variation of the mean of n independent counts is sqrt((1/mean + 1/k) / n). With a profile the recovery and k of its count model are used.

**Sequential interval.** The records of all three stages are ordered by their EPG estimate. A true EPG belongs to the interval of an observed record with estimate x when, at that EPG, both P(estimate ≥ x) and P(estimate ≤ x) exceed (1 − conf)/2; the set is found on a grid of log(EPG), its ends are refined by root finding, and the interval is its hull. With known parameters the coverage is at least conf for every true EPG over all records. With parameter ranges half of 1 − conf goes to the parameters and the limits are taken over the corners of the ranges.

### GL7. Assumptions

- The method profile describes the procedure actually used: chamber, dilution, flotation solution, counting variant, host faeces and egg type.
- Counts follow the count model of the profile: negative binomial with mean recovery × EPG / factor and dispersion k between independently prepared samples.
- Recovery does not depend on the EPG level; a calibration tests this.
- Replicates and spiked calibration samples are prepared independently; this is assumed and cannot be tested from the counts.
- Every positive count is an egg of the target parasite: there are no false positives.
- Herds: one examination per animal, independent examinations, and animals whose egg loss resembles that of the spiked samples.
- Gamma aggregation model: the EPG of infected animals follows a gamma distribution; the model check tests this.
- Sequential protocol: the two grids see a share p of the eggs of the same chamber filling; the flotation slide is a separate preparation; the stages are read in the order grids, whole chamber, slide.

### GL8. Limitations

- The built-in profiles come from one laboratory, one chamber type, three egg types and dog and pig faeces, and were fitted to the published summary tables. For other procedures calibrate from your own spiked samples or enter published parameters.
- All validation of the reference study used eggs added to faeces free of parasite eggs, not eggs shed by naturally infected animals [\[1\]](#8-references).
- *Trichuris* spp.: the *Trichuris* eggs of the reference study were eggs of *T. ovis* from females taken from the caecum of experimentally infected mice, spiked into dog faeces [\[1\]](#8-references). Neither the dog whipworm *T. vulpis* nor samples from naturally infected dogs were tested. The built-in *Trichuris* spp. profiles are therefore an extrapolation, to be confirmed locally, for example by calibration with spiked samples (step B3).
- Detection limits above the highest spiking level (300 eggs/g for the built-in profiles) are extrapolations; the output marks them.
- The published whole-chamber factors are 1/slope of regressions with a positive intercept; as plain multipliers they overestimate, most at low counts.
- Without `--recovery-ci` and `--k-ci`, entered parameters are treated as known and the intervals do not include their uncertainty.
- The model check of the herd analysis detects strongly bimodal herds but not every departure from the gamma distribution. The limits without assumptions need no such check, but they are wide.
- Prevalence of infection has no upper limit without assumptions: an animal with a very low EPG is almost always negative, so negative results never exclude that all animals are infected.
- Sequential protocol: the package does not estimate p from data. The derived value follows from the recoveries of the profiles; if the grids hold a different share of the chamber's eggs in your laboratory, give p explicitly.
- Sequential protocol: exactly three stages, in the order grids, chamber, slide. The grid profile enters only through p; counts on the grids follow the chamber's dispersion.
- Sequential protocol: the limits of detection use the count model, not a detection curve fitted to the protocol.
- Sequential protocol: the coverage of the interval holds over all records, not for each stage, and the estimate is biased upwards at low EPG; near the limit of detection read the interval, not the estimate alone.
- Sequential protocol: with parameter ranges only the confidence levels stored in the profiles are available, namely 0.90, 0.95, 0.975 (sequential\_epg); 0.95, 0.975, 0.9875 (protocol\_lod). The coverage inside the ranges was checked by simulation, not proved.
- Sequential protocol: there is no command-line subcommand and there are no herd functions yet; use the Python library or the form of the browser application.

### GL9. Validation at a glance

Main results of the validation reports of the package, as summarised in its README; each item names the report that holds the full results.

- The published tables are internally consistent: the limits of detection in Table 4 of Kochanowski et al. (2013) are reproduced from the shares of positive samples in Table 3 of Kochanowski et al. (2013) for 16 of 16 combinations of egg type, faeces and counting variant. (source: `validation/REPORT.md`)
- The two-parameter detection curve is not rejected in 16 of 16 combinations (parametric bootstrap of the deviance). (source: `validation/REPORT.md`)
- The Poisson interval keeps its coverage only if counts are Poisson: at the dispersion found for *Toxocara canis* (k = 4.4) its mean coverage falls to 74%, while the negative binomial interval keeps the nominal 95%. (source: `validation/REPORT.md`, section 6)
- Calibration in the spiking design of the reference study: the 95% intervals of recovery, k, LOD50 and LOD95 contain the true value in 94.4% to 98.0% of simulated studies. (source: `validation/CALIBRATION_REPORT.md`)
- Herd limits without assumptions contain the true fraction at or above the threshold in at least 99.7% of simulated herds in every scenario, including the least favourable distributions. (source: `validation/HERD_REPORT.md`)
- Sequential protocol: with known parameters the exact coverage of the interval of `sequential_epg` is at least 0.954 at conf 0.95, for every true EPG examined. (source: `validation/PROTOCOL_REPORT.md`)
- The share p was estimated from the 2013 data and from published spiking studies of gastrointestinal nematode eggs in cattle, sheep and horse faeces [\[7\]](#8-references) [\[8\]](#8-references). The literature values (0.3072 to 0.3240) lie inside the recommended range of every built-in combination, but below the 2013 estimates for *A. suum*. A third study read only the grids and gives no information on p [\[9\]](#8-references). (source: `validation/PROTOCOL_P_REPORT.md`)

### GL10. Licence and reuse

Text and figures of this protocol: Creative Commons Attribution 4.0 International ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)). Software mcmaster-epg: MIT licence ([LICENSE](https://github.com/maciejkochanowski/mcmaster-epg/blob/main/LICENSE)). The protocol may be copied, adapted and redistributed with attribution (step G3).

## 2. Materials

Values are those of the reference study [\[1\]](#8-references) or of the package; items for which neither states a value are marked accordingly.

**Table 3.** Laboratory materials.

| Item | Specification | Source |
|---|---|---|
| Faeces | Dog or pig faeces, 2 g per sample. The validation study used faeces of solid consistence, free of parasite eggs as confirmed by double flotation according to Fülleborn [\[10\]](#8-references). Collection and storage of routine samples: follow your laboratory SOP; not specified by the package or the reference study. | Kochanowski et al. 2013, Materials and Methods; package constant `FAECES_G` |
| Flotation solution | saturated magnesium sulphate solution (MgSO<sub>4</sub>), specific gravity 1.28; 28 ml per sample (faeces to solution 1:14; suspension 30 ml). In the reference study: saturated magnesium sulphate solution of specific gravity 1.28; specific gravity of the eggs: *Toxocara* 1.10, *Ascaris* 1.13, *Trichuris* 1.15; ratio of faeces to solution 1:14 as in Raynaud's modification. Preparation and density control: follow your laboratory SOP; not specified by the package or the reference study. | Kochanowski et al. 2013, Materials and Methods and Discussion; package `data.py` docstring |
| McMaster chamber | FiBL McMaster chamber (Research Institute of Organic Agriculture, Frick, Switzerland): two halves of 24 mm × 21 mm, each with one engraved grid of 10 mm × 10 mm; whole chamber 1.5 ml. The built-in profiles apply to this chamber. | Fig. 1 of Kochanowski et al. (2013) and the Materials and Methods of that paper (p. 265) |
| Flotation tube and cover slips | Tube of 14 ml; cover slips placed on the convex meniscus (flotation slide variant). Slides for reading the cover slip: follow your laboratory SOP; not specified by the package or the reference study. | Kochanowski et al. 2013, Materials and Methods |
| Microscope | Used at 100× magnification. | Kochanowski et al. 2013, Materials and Methods |
| Timer | 3 min for the chamber, 20 min for the tube. | Kochanowski et al. 2013, Materials and Methods |
| Balance and measuring vessels | For weighing the faeces and measuring the flotation solution. Type and accuracy: follow your laboratory SOP; not specified by the package or the reference study. | not specified |
| Gloves and protective equipment | As required by institutional biosafety rules (see Safety warnings). | institutional rules |
| Spiking material (calibration only, step B3) | Faeces free of eggs; eggs of the target parasite suspended in physiological saline (0.9% NaCl) and stored at 4 °C; microscope slides on which each egg dose is counted individually. | Kochanowski et al. 2013, Materials and Methods |
| Items not described | Sieves or filters, homogeniser or mixer, centrifuge, pipettes or other devices for filling the chamber. In the reference study sieving or filtering, homogenisation or mixing, centrifugation of the tube, storage of the faeces and details of the filling technique are not stated. Follow your laboratory SOP; not specified by the package or the reference study. | Kochanowski et al. 2013, Materials and Methods |

The command line, the Python library and the browser application run the same package and give identical results.

**Table 4.** Software.

| Item | Specification | Link |
|---|---|---|
| mcmaster-epg 1.1.0 | Python package with the command `mcmaster-epg` and the Python library `mcmaster_epg`. Install with `pip install mcmaster-epg`. MIT licence; concept DOI 10.5281/zenodo.24662026. | [https://pypi.org/project/mcmaster-epg/](https://pypi.org/project/mcmaster-epg/) |
| Python, NumPy, SciPy | Python 3.10 or later; NumPy 1.22 or later and SciPy 1.8 or later, installed with the package. | [https://www.python.org/](https://www.python.org/) |
| Optional extra `validation` | `pip install mcmaster-epg[validation]` (matplotlib, SciencePlots); needed only to reproduce the validation reports. | [https://github.com/maciejkochanowski/mcmaster-epg](https://github.com/maciejkochanowski/mcmaster-epg) |
| Browser application | No installation: the same package runs in the browser (Pyodide, WebAssembly), with one form per command and a form for the sequential reading protocol. The first visit downloads the Python runtime. Run times: 10 to 20 s at the first visit; up to a minute for the herd bootstrap or calibrate. Nothing typed or uploaded leaves the device; the page uses no cookies, analytics or local storage. | [https://maciejkochanowski.github.io/mcmaster-epg/](https://maciejkochanowski.github.io/mcmaster-epg/) |
| Bioconda | Recipe submitted; pending acceptance, not yet available. |  |
| Source code, example files and this protocol | GitHub repository; `examples/spiked_example.csv` (simulated spiked samples) and `docs/protocol/data/` (synthetic example files of this protocol). | [https://github.com/maciejkochanowski/mcmaster-epg](https://github.com/maciejkochanowski/mcmaster-epg) |
| Tools for reduction tests and hierarchical models | `eggCounts`, `bayescount` or fecrt.com; they take the raw count and correction factor that mcmaster-epg exports (step G1). Not required for this protocol. |  |

## 3. Safety warnings

Eggs of *Toxocara* and *Ascaris* can be infective and are zoonotic. Wear gloves when handling faeces and egg suspensions, keep good hand hygiene, and follow your institution's biosafety and waste rules. Disinfect surfaces and equipment according to your laboratory SOP.

The software is a research and teaching tool. Its results are only as good as the method profile and the counts; they do not replace the judgement of the laboratory.

## 4. Before start

1. **Define the question.** Use the decision guide below ([Fig. 3](#figure-3)) to match the question to a task, a command and the steps of this protocol.
2. **Fix the method completely and record it.** Mass of faeces, volume and type of flotation solution, chamber, counting variant and reading rule (one variant, or the sequential protocol). The method profile must describe exactly this method.
3. **Choose the route to a method profile.** Built in only if the method equals the 2013 procedure (steps A1 to A4, FiBL chamber, a validated egg type in dog or pig faeces); otherwise entered from a publication (step B2) or calibrated from your own spiked samples (step B3).
4. **Install or open the software.** Install with `pip install mcmaster-epg` and check the version with `python -c "import mcmaster_epg; print(mcmaster_epg.__version__)"`, which should print `1.1.0`. Alternatively open the browser application and wait until its buttons read *Calculate*.
5. **Prepare the record sheet.** Columns: sample, variant or stage, count, replicate (step A5).
6. **For herds.** Plan one count per animal from independent examinations (step F1).

## 5. Decision guide

Find the question, then follow the step. Commands are shown in general form: replace the capitals by values. Each task has a form of the same name in the browser application.

<a id="figure-3"></a>

![Decision tree leading from typical questions to the commands epg, batch, lod, plan, profile, calibrate, sequential, herd and survey.](figures/fig03-decision-tree.svg)

**Figure 3.** *Choosing a task.* An index, grouped by section of this protocol, from typical questions to the command, the form of the browser application and the steps (see the decision guide).

**Table 5.** Decision guide: from the question to the task.

| Question | Task | Command or function | Browser form | Steps |
|---|---|---|---|---|
| What is the EPG of one sample, and how certain is it? | epg | `mcmaster-epg epg COUNT --variant V [--species S]` | [`#epg`](https://maciejkochanowski.github.io/mcmaster-epg/#epg) | [C1](#c1-epg-with-exact-confidence-limits), [C2](#c2-correct-for-egg-loss) |
| Do several readings of one sample agree? | epg with replicates | `mcmaster-epg epg N1 N2 ... --variant V` | [`#epg`](https://maciejkochanowski.github.io/mcmaster-epg/#epg) | [C3](#c3-combine-replicate-readings) |
| How do I analyse many samples at once? | batch | `mcmaster-epg batch FILE.csv` | [`#batch`](https://maciejkochanowski.github.io/mcmaster-epg/#batch) | [C5](#c5-analyse-many-samples) |
| What is the smallest EPG that the method detects? | lod | `mcmaster-epg lod --variant V [--species S] --probability 0.5` (or `0.95`) | [`#lod`](https://maciejkochanowski.github.io/mcmaster-epg/#lod) | [D1](#d1-determine-lod50-and-lod95) |
| How many replicate preparations give the precision I need? | plan | `mcmaster-epg plan EPG --variant V --cv CV [--species S]` | [`#plan`](https://maciejkochanowski.github.io/mcmaster-epg/#plan) | [D2](#d2-plan-replicates-for-a-target-precision) |
| What are the parameters of a built-in profile? | profile | `mcmaster-epg profile --variant V --species S [--matrix pig]` | [`#profile`](https://maciejkochanowski.github.io/mcmaster-epg/#profile) | [B1](#b1-use-a-built-in-profile) |
| My procedure is not the 2013 procedure. | profile, calibrate | `mcmaster-epg profile ... --out FILE.json`; `mcmaster-epg calibrate SPIKED.csv --multiplier F` | [`#calibrate`](https://maciejkochanowski.github.io/mcmaster-epg/#calibrate) | [B2](#b2-enter-parameters-from-a-publication), [B3](#b3-calibrate-from-spiked-samples), [B4](#b4-use-and-share-the-profile) |
| I read the grids first, then the whole chamber, then a slide. | sequential | `sequential_epg(stage, count, protocol)` (Python), or the Sequential reading form | [`#sequential`](https://maciejkochanowski.github.io/mcmaster-epg/#sequential) | [E1](#e1-read-in-stages-and-record-the-stage) to [E5](#e5-state-p-and-test-its-influence) |
| Herd: what are the mean EPG and the share of animals above a treatment threshold? | herd | `mcmaster-epg herd COUNTS --variant V --species S --threshold T` | [`#herd`](https://maciejkochanowski.github.io/mcmaster-epg/#herd) | [F1](#f1-prepare-one-count-per-animal) to [F4](#f4-check-the-model-and-the-warnings) |
| Herd: how many animals must I examine to find infection? | survey | `mcmaster-epg survey --variant V --species S --prevalence P --threshold T` | [`#survey`](https://maciejkochanowski.github.io/mcmaster-epg/#survey) | [F5](#f5-determine-the-survey-size) |
| How do I pass the data to eggCounts or a reduction test? | epg --json | `mcmaster-epg epg ... --json` (fields `total_count`, `cf_total`) | [`#epg`](https://maciejkochanowski.github.io/mcmaster-epg/#epg) | [G1](#g1-export-the-results) |

## A. Sample preparation and counting

Steps A1 to A6 follow the procedure of the reference study, in which 28 ml of saturated magnesium sulphate solution were added to 2 g of faeces; the chamber or the tube was filled with the suspension, the tube until a convex meniscus formed, with a cover slip on top; the chamber was examined after 3 min and the tube after 20 min; eggs were counted at 100× magnification in one grid, two grids, the whole chamber and on the flotation slide [\[1\]](#8-references). Values come from the paper or the package. Where both are silent the step says so; follow your laboratory SOP there.

### A1. Prepare the suspension

**Purpose.** Produce a suspension of fixed dilution, on which every multiplication factor of this protocol rests.

**Action.** Weigh 2 g of faeces and add 28 ml of saturated magnesium sulphate solution (MgSO<sub>4</sub>), specific gravity 1.28 [\[1\]](#8-references). This is the ratio of faeces to flotation solution of Raynaud's modification (1:14). Homogenisation, mixing, sieving or filtering: follow your laboratory SOP; not specified by the package or the reference study.

**Expected result.** A suspension of 30 ml, that is 15 ml per gram of faeces.

> [!NOTE]
> Every factor used later assumes this dilution. For another mass or volume give `--faeces-g` and `--flotation-ml` together with `--counted-ml`, or calibrate a profile for the procedure (step B3). The validation study used faeces of solid consistence, free of parasite eggs as confirmed by double flotation according to Fülleborn [\[10\]](#8-references). Collection, handling and storage of routine samples: follow your laboratory SOP; not specified by the package or the reference study.

> [!WARNING]
> Faeces may contain infective parasite stages; wear gloves (see Safety warnings).

**Source.** Faeces mass, flotation volume and solution: Kochanowski et al. 2013, Materials and Methods (p. 265); specific gravity and ratio: Discussion (p. 271); suspension volume and volume per gram: package, `geometric_factor` docstring.

### A2. Fill the chamber and wait

**Purpose.** Give the eggs, which are lighter than the flotation solution, time to float before the reading.

**Action.** Fill the McMaster chamber with the suspension and examine it after 3 min [\[1\]](#8-references). Filling technique (mixing immediately before filling, the device used, avoidance of air bubbles): follow your laboratory SOP; not specified by the package or the reference study.

**Expected result.** A filled chamber, both halves, ready to be read at the stated time.

> [!WARNING]
> In the reference study the eggs of all species tended to accumulate in the central part of the chamber, in the grids [\[1\]](#8-references). The nominal factors assume eggs spread evenly through the chamber; the method profile of each counting variant carries its own recovery, so read the variant that the profile describes.

**Source.** Waiting time: Kochanowski et al. 2013, Materials and Methods (p. 265); accumulation in the grids: Discussion (p. 271); specific gravity of the eggs: Discussion (p. 271).

### A3. Count the eggs in one counting variant

**Purpose.** Obtain an integer count from a defined part of the chamber; the part read fixes the factor and the method profile.

**Action.** Count the eggs at 100× magnification in the chosen part of the chamber [\[1\]](#8-references). The FiBL McMaster chamber has two halves, each of 24 mm × 21 mm and each carrying one engraved grid of 10 mm × 10 mm; the rest of a half is the field outside its grid. Read one of: **one grid**, the engraved grid of one half (nominal factor 100); **two grids**, the engraved grids of both halves (50); **whole chamber**, every field of both halves, inside and outside the grids (15). Record the variant with the count.

**Expected result.** One non-negative integer per reading, together with the variant read.

> [!NOTE]
> The variant fixes the nominal factor and the method profile ([Table 1](#table-1), [Fig. 2](#figure-2)). Counting rules for eggs on the grid lines and identification criteria: follow your laboratory SOP; not specified by the package or the reference study.

**Source.** Magnification and chamber dimensions: Fig. 1 of Kochanowski et al. (2013) and the Materials and Methods of that paper (p. 265); factors: its Discussion (p. 270) and the package constant `RAYNAUD_FACTORS`.

<a id="figure-2"></a>

![Diagram of the four counting variants as sampling fractions, with volume read, nominal factor, recovery and dispersion, and of the path from a count to the nominal and corrected EPG, their intervals and the limits of detection.](figures/fig02-variant-model.svg)

**Figure 2.** *Counting variants as a statistical model.* (A) Each counting variant reads a fraction of the suspension: one grid (the engraved grid of one cell), two grids (one grid in each cell), the whole chamber (the whole area of both cells) or the flotation slide (a separate preparation). The bar shows the volume read that the nominal factor implies, on the scale of the chamber (1.5 ml); the flotation slide is not defined by a volume. A method profile adds the recovery r (egg loss is 1 − r) and the dispersion k between independently prepared samples, here the built-in profiles of *Toxocara canis* in dog faeces (examples E10a to E10d). The share p of the chamber's eggs that lie on the two grids links the two grids with the whole chamber in the sequential reading protocol (*Ascaris suum* in pig faeces, example E19). (B) The count enters the nominal EPG with an exact Poisson interval and the corrected EPG with an interval for Poisson or negative binomial counts; the limits of detection follow from the same factor, recovery and k. Worked values: example E04. The counting areas themselves are shown in [Fig. 2 of P1](https://www.protocols.io/view/quantitative-faecal-egg-count-by-the-mcmaster-tech-ktc4cwiyx).

### A4. Read a flotation slide (optional variant)

**Purpose.** Read a separate preparation of the suspension: as a variant of its own, or as the third stage of the sequential protocol (Section E).

**Action.** Fill the 14 ml tube with the suspension until a convex meniscus forms, place a cover slip on top, and count the eggs on the cover slip after 20 min at 100× magnification (flotation slide, nominal factor 7) [\[1\]](#8-references). No centrifugation is described for the tube. Transfer of the cover slip and any further handling: follow your laboratory SOP; not specified by the package or the reference study.

**Expected result.** An integer count for the flotation slide.

> [!WARNING]
> The nominal factor 7 underestimates the EPG about five- to nine-fold in the spiked samples (effective factor 38 to 65); report the corrected EPG for this variant (step C2). In the reference study the tube gave the lowest numbers of *Trichuris* eggs, which the authors relate to the high specific gravity of these eggs [\[1\]](#8-references).

**Source.** Tube volume, meniscus, cover slip and waiting time: Kochanowski et al. 2013, Materials and Methods (p. 265); observation on *Trichuris*: Discussion (p. 270); effective factor: package README, Flotation slide.

### A5. Record the stage and the raw count

**Purpose.** Keep the information that the analyses need; the product count × factor discards it.

**Action.** For every reading record the sample identifier, the counting variant (in the sequential protocol: the stage at which the reading stopped), the raw count and the replicate number. Do not store only the product count × factor.

**Expected result.** A record sheet with one row per reading: sample, variant or stage, count, replicate.

> [!NOTE]
> The interval of the sequential protocol (step E2) and the checks of stored values (step E4) need the stage and the count. In the sequential protocol a stored product overstates low EPG, because a sample with one egg on the grids is stored with the large factor while a sample without eggs there is read further (README, Sequential reading protocol).

**Source.** Package README, Sequential reading protocol.

### A6. Prepare replicates independently

**Purpose.** Capture the variation between preparations, not only counting error.

**Action.** When a sample is examined more than once, prepare each replicate independently: a new portion of faeces, a new suspension and a new filling. A second reading of the same filling is not a replicate.

**Expected result.** Independent counts of one sample, for `epg` (step C3) or for replicate planning (step D2).

> [!NOTE]
> The dispersion k of a profile describes variation between independently prepared samples. The negative binomial intervals and replicate planning rely on that definition.

**Source.** Package README, Replicate planning and Your own method.

## B. Choose the method profile

A method profile describes one procedure completely: factor, recovery, dispersion and their uncertainty. Choose the route in this order: *built in* if the procedure is the 2013 procedure in every respect (B1); *entered* if a publication gives recovery and dispersion for your procedure (B2); *calibrated* if you can spike faeces with known numbers of eggs (B3). Every command then uses the profile in the same way (B4).

### B1. Use a built-in profile

**Purpose.** Apply the parameters estimated from the spiked samples of the reference study when the procedure is identical.

**Action.** Print the profile for the counting variant, egg type and faeces you use; add `--out FILE.json` to save it. `--matrix pig` is accepted only with `--species ascaris_suum`.

**Command.**

```bash
mcmaster-epg profile --variant whole_chamber --species ascaris_suum --matrix pig
```

**In the web app.** Browser application → Method profile (`#profile`) → Counting factor: Counting variant, Area read: whole chamber (factor 15) → Egg loss and dispersion: Built-in parasite and faeces, Parasite: Ascaris suum, Faeces: pig → Calculate → Download profile (JSON).

**Expected result.** Two lines: the profile name with the factor, the recovery with its 95% range and the dispersion k with its 95% range; then LOD50 and LOD95 with their intervals.

*Output of example E10o:*

```text
$ mcmaster-epg profile --variant whole_chamber --species ascaris_suum --matrix pig
ascaris_suum, pig, whole chamber (Kochanowski et al. 2013): factor 15, recovery 0.74 (95% range 0.697 to 0.796), dispersion k none (Poisson) (95% range 31.3 to inf)
LOD50 13.5 EPG (6.2 to 18.6), LOD95 37.8 EPG (27.4 to 68.3)
```

Here the dispersion is "none (Poisson)": no overdispersion was found for this combination, and the upper end of the range of k is infinite.

> [!WARNING]
> A built-in profile is valid only for the procedure of steps A1 to A4. Combinations that the reference study did not validate stop with an error (Troubleshooting, T03).

Open in the web app: [Open the Method profile form](https://maciejkochanowski.github.io/mcmaster-epg/#profile)

### B2. Enter parameters from a publication

**Purpose.** Describe a procedure validated elsewhere by its factor, recovery and dispersion.

**Action.** Give the factor (`--variant`, `--multiplier` or `--counted-ml`), the recovery with its 95% interval (`--recovery`, `--recovery-ci LOW HIGH`) and k with its 95% interval (`--k`, `--k-ci LOW HIGH`; `inf` is allowed as the upper limit). Save them with `profile --out`, or pass them directly to any command.

**Command.**

```bash
mcmaster-epg profile --multiplier 50 --recovery 0.6 --recovery-ci 0.5 0.7 --k 6 --out paper.json
mcmaster-epg epg 3 --multiplier 50 --recovery 0.6 --recovery-ci 0.5 0.7 --k 6
```

**In the web app.** Browser application → One sample (`#epg`) → Egg loss and dispersion: Entered by hand → Recovery with its lower and upper limit, k → Calculate.

**Expected result.** The first command describes and saves the profile; the second applies the same parameters to a count. The corrected factor is factor / recovery, marked "entered recovery", and the interval includes k.

*Output of example E11:*

```text
$ mcmaster-epg profile --multiplier 50 --recovery 0.6 --recovery-ci 0.5 0.7 --k 6 --out paper.json
entered parameters: factor 50, recovery 0.6 (95% range 0.5 to 0.7), dispersion k 6 (95% range 6 to 6)
LOD50 61.2 EPG (52.5 to 73.5), LOD95 323.8 EPG (277.5 to 388.5)
written to paper.json
$ mcmaster-epg epg 3 --multiplier 50 --recovery 0.6 --recovery-ci 0.5 0.7 --k 6
EPG 150 (95% CI 30.9 to 438.4)
Corrected EPG 250 (95% CI 47 to 1171), factor 83.3 (entered recovery)
  interval includes between-sample dispersion k = 6.0
LOD50 61 EPG (52 to 73), LOD95 324 EPG (278 to 389)
```

> [!NOTE]
> Without `--recovery-ci` and `--k-ci` the parameters are treated as known, and the intervals omit their uncertainty. Entered 95% intervals are converted to other levels assuming a normal distribution of the logarithm of the parameter. When no interval of k is given, its range collapses to the point value, as the first line of the output shows.

Open in the web app: [Open the One sample form](https://maciejkochanowski.github.io/mcmaster-epg/#epg)

### B3. Calibrate from spiked samples

**Purpose.** Estimate recovery, dispersion and limits of detection for your own procedure: any chamber, dilution, flotation solution, host and parasite.

**Action.** **Design.** Spike faeces free of eggs with known numbers of eggs at several levels, with more levels near the expected limit of detection. Precision of the recovery, from the package README: 8 levels × 20 samples: recovery about ±12%; 5 levels × 10 samples: about ±21%.

**Doses.** Count the eggs of each dose individually. In the reference study each dose was prepared by counting the eggs individually in a drop of about 0.1 ml of saline on a slide; the eggs were rinsed into the faecal sample with flotation solution, the rinsing volume was subtracted from the 28 ml, and the slide was re-examined to make sure that all eggs had been removed [\[1\]](#8-references).

**Preparation.** Prepare and read every spiked sample independently and exactly as a routine sample, one reading per sample.

**Data file.** One row per sample with the columns `sample,level,count` (`level`: eggs per gram added; `count`: eggs counted in one reading). Comma, semicolon or tab separated; decimal comma accepted.

**Fit.** Run `calibrate` with the factor of the reading and a name for the method.

**Check.** Read the report before using the profile (see Expected result).

**Command.**

```bash
mcmaster-epg calibrate examples/spiked_example.csv --multiplier 50 --name "example lab, two grids" --out lab.json --report lab.md
```

**In the web app.** Browser application → Calibrate (`#calibrate`) → Spiked samples (CSV file): choose a file, or Load the example file → Counting factor of the reading: Multiplication factor 50 → Method name → Calculate → Download profile (JSON), Download report (Markdown), or Use this profile in the other tools.

**Expected result.** The command writes the profile `lab.json` and the report `lab.md`, and prints the profile:

*Output of example E12:*

```text
$ mcmaster-epg calibrate examples/spiked_example.csv --multiplier 50 --name "example lab, two grids" --out lab.json --report lab.md
profile written to lab.json, report to lab.md
example lab, two grids: factor 50, recovery 0.621 (95% range 0.485 to 0.798), dispersion k 2.46 (95% range 1.27 to 4.99)
```

The report (`lab.md`) gives the estimates with profile-likelihood intervals, the checks and observed against predicted values at every level:

<details><summary>Output of example E12b (33 lines)</summary>

```text
$ lab.md
# Calibration: example lab, two grids

60 spiked samples at 6 levels (25 to 800 eggs/g); nominal factor 50.

## Estimates

| Parameter | Estimate | 95% interval |
|---|---:|---:|
| Recovery | 0.621 | 0.485 to 0.798 (profile likelihood) |
| Corrected factor (factor / recovery) | 80.6 | 62.6 to 103.1 |
| Dispersion k | 2.46 | 1.27 to 4.99 (profile likelihood) |
| LOD50 (eggs/g) | 64.5 | 50.2 to 86.3 (count model, profile likelihood) |
| LOD95 (eggs/g) | 471.6 | 306.4 to 1016.8 (count model, profile likelihood) |

## Checks

- Linearity: slope of log mean count on log level 0.994; test of slope 1: p = 0.957.
- Overdispersion against Poisson: p = 1.6e-13.
- Detection curve fitted to the share of positive samples (independent of the count model): LOD50 54.7 (22.8 to 90.9), LOD95 301.3 (167.6 to 901.3), slope 0.86 (1 = Poisson-like); goodness of fit p = 0.286.

## Levels

| Level (eggs/g) | Samples | Mean count | SD | Positive | Predicted mean | Predicted positive |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 10 | 0.70 | 0.82 | 50% | 0.31 | 25% |
| 50 | 10 | 0.50 | 0.85 | 30% | 0.62 | 43% |
| 100 | 10 | 1.00 | 1.05 | 60% | 1.24 | 63% |
| 200 | 10 | 2.20 | 1.62 | 90% | 2.48 | 82% |
| 400 | 10 | 3.40 | 1.58 | 100% | 4.97 | 93% |
| 800 | 10 | 12.80 | 10.63 | 100% | 9.93 | 98% |

Model: counts negative binomial with mean recovery x level / factor and dispersion k, fitted by maximum likelihood; each row is assumed to be an independently prepared spiked sample.
```

</details>

Before using the profile, read the three checks. *Linearity*: the slope of log mean count on log level should be close to 1, and the test of slope 1 should give no evidence against proportionality. *Overdispersion*: a small p shows that counts vary more than Poisson counts, so a finite k is needed. *Detection curve*: an independent fit to the share of positive samples; its goodness of fit should not reject it. In the levels table, observed and predicted means and shares of positive samples should agree within the variation expected from the number of samples per level.

> [!NOTE]
> The example file is simulated (60 samples, 6 levels from 25 to 800 eggs/g, 10 each, factor 50, true recovery 0.6, k = 6) and shows only the format (`examples/README.md`). In this draw the 95% interval of k does not contain the value used in the simulation, as a 95% interval fails to do in about one study in twenty; the other intervals contain their true values.

> [!WARNING]
> Counts must come from independently prepared samples, not from re-reading one chamber: the calibration assumes this and cannot test it.

Open in the web app: [Open the Calibrate form](https://maciejkochanowski.github.io/mcmaster-epg/#calibrate)

### B4. Use and share the profile

**Purpose.** Apply the calibrated or entered parameters to every analysis and keep them with the results.

**Action.** Pass the file with `--profile` to `epg`, `lod`, `plan`, `herd`, `survey` or `batch`. The profile contains its own factor; leave out `--variant`, `--multiplier` and `--counted-ml`.

**Command.**

```bash
mcmaster-epg epg 3 --profile lab.json
```

**In the web app.** Browser application → after Calibrate: Use this profile in the other tools; or in any form: Egg loss and dispersion → Method profile file → A file on this device.

**Expected result.** The corrected EPG now uses the calibrated factor ("calibrated recovery"), its interval includes the calibrated k, and the limits of detection come from the count model fitted to the spiked samples.

*Output of example E13:*

```text
$ mcmaster-epg epg 3 --profile lab.json
EPG 150 (95% CI 30.9 to 438.4)
Corrected EPG 242 (95% CI 40 to 2218), factor 80.6 (calibrated recovery)
  interval includes between-sample dispersion k = 2.5
LOD50 65 EPG (50 to 86), LOD95 472 EPG (306 to 1017)
```

> [!NOTE]
> The JSON file holds the factor, the parameters with their ranges and the calibration data. Archive it with the results and name it in reports (step G2). In the browser a profile from the calibration is kept only until the page is reloaded; download it to keep it.

## C. Single samples

Every command takes the method in the same way: a factor (`--variant`, `--multiplier`, or `--counted-ml` with `--faeces-g` and `--flotation-ml`) and, optionally, one source of egg loss and dispersion (`--profile`, `--species` with `--matrix`, or `--recovery` and `--k` with their intervals). Without a source of egg loss the nominal method is used.

### C1. EPG with exact confidence limits

**Purpose.** Convert a count into EPG with an exact confidence interval for counting error.

**Action.** Give the count and the counting variant. For another set-up give the volume read with the faeces mass and flotation volume instead of the variant. In Python, `epg` and `epg_ci` give the same values.

**Command.**

```bash
mcmaster-epg epg 7 --variant whole_chamber
mcmaster-epg epg 7 --counted-ml 1.0 --faeces-g 2 --flotation-ml 28
python docs/protocol/tools/api_example.py
```

**In the web app.** Browser application → One sample (`#epg`) → Eggs counted → Counting factor: Counting variant (or Volume read, Faeces, Flotation solution) → Egg loss and dispersion: None → Calculate.

**Expected result.** The nominal EPG with its exact (Garwood) 95% interval:

*Output of example E01:*

```text
$ mcmaster-epg epg 7 --variant whole_chamber
EPG 105 (95% CI 42.2 to 216.3)
```

The factor computed from the volumes gives the same result:

*Output of example E05:*

```text
$ mcmaster-epg epg 7 --counted-ml 1.0 --faeces-g 2 --flotation-ml 28
EPG 105 (95% CI 42.2 to 216.3)
```

The Python library gives the same values; the session also shows the Poisson limit of detection, replicate planning, the fitted limits of a built-in profile, a factor from volumes and an entered profile:

*Output of example E20:*

```text
$ python docs/protocol/tools/api_example.py
>>> from mcmaster_epg import (epg, epg_ci, detection_limit, replicates_for_cv,
...                           fitted_limits, multiplier)
>>> from mcmaster_epg.profile import manual_profile
>>> epg(7, 15)
105
>>> epg_ci(7, 15)
(42.215445772798006, 216.34013042553565)
>>> round(detection_limit(15, probability=0.95), 1)
44.9
>>> replicates_for_cv(150, 15, target_cv=0.1)
10
>>> lim = fitted_limits("toxocara_canis", "dog", "whole_chamber")
>>> {k: tuple(round(x, 1) for x in v) for k, v in lim.items()}
{'lod50': (25.1, 14.2, 37.2), 'lod95': (154.2, 111.0, 240.0)}
>>> multiplier(mass_g=2, suspension_ml=30, counted_ml=0.15)
100.0
>>> paper = manual_profile(50, recovery=0.6, k=6, recovery_ci=(0.5, 0.7))
>>> print(paper.describe())
entered parameters: factor 50, recovery 0.6 (95% range 0.5 to 0.7), dispersion k 6 (95% range 6 to 6)
```

> [!NOTE]
> This is the nominal method: no egg loss and Poisson counts. The interval covers counting error only. It is too narrow when preparations differ more than counting error explains (step C3), and it does not correct for egg loss (step C2).

Open in the web app: [Open the One sample form](https://maciejkochanowski.github.io/mcmaster-epg/#epg)

### C2. Correct for egg loss

**Purpose.** Estimate the EPG of the sample rather than that of the counted volume, with the variation between preparations in the interval.

**Action.** Add one source of egg loss and dispersion: `--species` (built in, with `--matrix` for pig faeces), `--profile FILE` or `--recovery` and `--k`. Add `--json` for the full record (step G1).

**Command.**

```bash
mcmaster-epg epg 6 --variant whole_chamber --species toxocara_canis
```

**In the web app.** Browser application → One sample (`#epg`) → Egg loss and dispersion: Built-in parasite and faeces → Parasite, Faeces → Calculate.

**Expected result.** Four lines: the nominal EPG; the corrected EPG with its interval, the corrected factor and its source; the dispersion included in that interval; LOD50 and LOD95 of the profile with the published LOD.

*Output of example E02:*

```text
$ mcmaster-epg epg 6 --variant whole_chamber --species toxocara_canis
EPG 90 (95% CI 33.0 to 195.9)
Corrected EPG 276 (95% CI 80 to 1249), factor 46 (published factor)
  interval includes between-sample dispersion k = 4.4
LOD50 25 EPG (14 to 37), LOD95 154 EPG (111 to 240); published LOD 25 EPG
```

In the JSON record (step G1) read also `correction_source` (`published factor` for the whole chamber of a built-in combination, otherwise `count model`), `within_quantitative_range` (whether the corrected EPG lies in the range of levels on which the published regression was fitted) and `lod95_extrapolated` (LOD95 above the highest spiking level).

> [!NOTE]
> For the whole chamber of a built-in combination the correction uses the published empirical factor: 46 (*T. canis*), 28 (*Trichuris* spp.), 21 (*A. suum*). These factors are 1/slope of regressions with a positive intercept and, as plain multipliers, overestimate most at low counts. For the other variants the corrected factor is the nominal factor divided by the recovery of the count model.

<a id="figure-4"></a>

![Interval plot on a logarithmic EPG axis comparing the nominal and the corrected EPG of one sample, with markers for LOD50 and LOD95.](figures/fig04-interval-plot.svg)

**Figure 4.** *Result for one sample.* A whole-chamber count of 6 *Toxocara canis* eggs in dog faeces (example E04): the nominal EPG with its exact Poisson interval and the corrected EPG with its negative binomial interval, which includes egg loss and the variation between preparations, on a logarithmic axis; LOD50 and LOD95 of the profile are marked.

Open in the web app: [Open the One sample form](https://maciejkochanowski.github.io/mcmaster-epg/#epg)

### C3. Combine replicate readings

**Purpose.** Pool independent readings of one sample and test whether they agree within counting error.

**Action.** Give all counts of the sample, separated by spaces; they are pooled. With two or more readings the index of dispersion is printed [\[5\]](#8-references).

**Command.**

```bash
mcmaster-epg epg 0 0 0 40 --variant one_grid
```

**In the web app.** Browser application → One sample (`#epg`) → Eggs counted: several numbers separated by spaces or commas → Calculate.

**Expected result.** The pooled EPG with its interval, then the index of dispersion with its p-value:

*Output of example E03:*

```text
$ mcmaster-epg epg 0 0 0 40 --variant one_grid
EPG 1000 (95% CI 714.4 to 1361.7), mean of 4 readings
Index of dispersion 40.00 (p = 7.72e-26): readings vary more than counting error; the interval is too narrow
```

Here the readings vary far more than counting error explains, and the output states that the interval is too narrow.

> [!NOTE]
> A small p means that the Poisson interval is too narrow. Analyse with a profile that includes k (step C2), and check whether the preparations were made in the same way (step A6).

### C4. Interpret a result near the limit of detection

**Purpose.** Avoid over-reading low counts and negative results.

**Action.** Compare the result with LOD50 and LOD95 of the profile and report the interval, not the point estimate alone. Report a negative reading as *no eggs seen*, together with the LOD95 of the profile: the EPG that would be detected in 95% of single examinations.

**In the web app.** Browser application → One sample (`#epg`) → result card: interval plot with the LOD50 and LOD95 markers ([Fig. 4](#figure-4)).

**Expected result.** A report of the form *EPG E (95% CI L to U); LOD50 A, LOD95 B EPG*, or *no eggs seen; LOD95 B EPG*, with the profile named; E, L, U, A and B stand for the printed values.

> [!NOTE]
> A negative count is not proof of absence: a sample at the LOD95 is still negative in one examination in twenty, and below LOD50 most examinations are negative. The published LOD of Table 4 of Kochanowski et al. (2013) is a different quantity (see LOD50 and LOD95 under Definitions, [GL3](#gl3-definitions)) and is not expected to equal the fitted LOD50.

### C5. Analyse many samples

**Purpose.** Analyse a series of samples in one run, with the same rules as `epg`.

**Action.** Prepare a CSV file with the columns `sample_id,counts` and, optionally, `variant,species,matrix`; separate replicate readings of one sample by `;`. Give the method either in the file (per row) or on the command line (for all rows), never both. Redirect the output to keep it (`> results.csv`).

**Command.**

```bash
mcmaster-epg batch docs/protocol/data/samples_example.csv
```

**In the web app.** Browser application → Batch (CSV) (`#batch`) → Samples (CSV file): choose a file, or Load example file → Counting factor: None: use the variant column of the file → Calculate → Download results.csv.

**Expected result.** One CSV row per sample with every field of `epg --json`:

*Output of example E18:*

```text
$ mcmaster-epg batch docs/protocol/data/samples_example.csv
sample_id,profile,variant,species,matrix,total_count,readings,positive,factor_nominal,cf_total,epg_nominal,epg_nominal_ci_low,epg_nominal_ci_high,conf,factor_corrected,correction_source,dispersion_k,epg_corrected,epg_corrected_ci_low,epg_corrected_ci_high,quantitative_range_low,quantitative_range_high,within_quantitative_range,published_lod,lod50,lod50_ci_low,lod50_ci_high,lod95,lod95_ci_low,lod95_ci_high,lod95_extrapolated,dispersion_index,dispersion_p
dog-01,"toxocara_canis, dog, whole chamber (Kochanowski et al. 2013)",whole_chamber,toxocara_canis,dog,6,1,True,15.0,15.0,90.0,33.02841380236277,195.89211033778028,0.95,46.0,published factor,4.364355807022221,276.0,79.88608403898716,1248.7298316344466,150,300,True,25,25.112448262575686,14.222337904654978,37.24993786644834,154.1815022450933,110.99225350994526,240.04530524958327,False,,
dog-02,"trichuris, dog, two grids (Kochanowski et al. 2013)",two_grids,trichuris,dog,2,1,True,50.0,50.0,100.0,12.110463927198255,361.234383386198,0.95,62.125527529317864,count model,17.77401747530537,124.25105505863573,14.739090021440607,519.9348704404135,,,,50,31.335767761173667,16.16020805249618,47.98039198950105,277.28448999383625,186.8854443210084,539.2424761740358,False,,
dog-03,"ascaris_suum, dog, one grid (Kochanowski et al. 2013)",one_grid,ascaris_suum,dog,1,2,True,100.0,50.0,50.0,1.265890399214495,278.5821695469449,0.95,101.43247670871659,count model,3.9953990006049844,50.716238354358296,1.2860602661385303,378.41366309397563,,,,100,61.88001770529737,35.8431973343764,90.38128316534808,651.3280436719803,376.5298673558508,2008.494516407949,True,1.0,0.31731050786291115
dog-04,"trichuris, dog, flotation slide (Kochanowski et al. 2013)",flotation_slide,trichuris,dog,4,1,True,7.0,7.0,28.0,7.6290576153842755,71.69112072782586,0.95,65.0782692204168,count model,3.558137348427048,260.3130768816672,57.63915604953793,1528.519656517657,,,,100,31.13447847792822,15.263357415237145,48.36580009069223,303.7013751543238,198.22625285566906,650.2796775415887,True,,
pig-01,"ascaris_suum, pig, whole chamber (Kochanowski et al. 2013)",whole_chamber,ascaris_suum,pig,12,1,True,15.0,15.0,180.0,93.00862663083329,314.4237757226544,0.95,21.0,published factor,,252.0,130.2120772831666,440.19328601171617,50,300,True,15,13.549542452787964,6.246185705411684,18.55772930375857,37.80874683066046,27.384649209044166,68.29074668630314,False,,
pig-02,"nominal, two grids",two_grids,,,3,1,True,50.0,50.0,150.0,30.933606144780075,438.36365348711615,0.95,,,,,,,,,,,,,,,,,,,
```

The row without a species uses the nominal method, so its corrected columns are empty; the row with two readings carries the index of dispersion.

> [!NOTE]
> The example file is synthetic (`docs/protocol/data/README.md`). If the file has a `variant` column, do not add method options on the command line (Troubleshooting, T04).

Open in the web app: [Open the Batch form](https://maciejkochanowski.github.io/mcmaster-epg/#batch)

## D. Detection limits and replicate planning

Limits of detection state what a negative result can exclude; replicate planning states how much work a given precision requires.

### D1. Determine LOD50 and LOD95

**Purpose.** State the smallest EPG that the procedure detects in half and in 95% of single examinations.

**Action.** Run `lod` with the counting variant and the profile; `--probability` selects the level (0.5 unless given). Compare the counting variants for the same egg type and faeces.

**Command.**

```bash
mcmaster-epg lod --variant one_grid --probability 0.95
mcmaster-epg lod --variant whole_chamber --species toxocara_canis
mcmaster-epg lod --variant one_grid --species ascaris_suum --matrix pig --probability 0.5
mcmaster-epg lod --variant one_grid --species ascaris_suum --matrix pig --probability 0.95
mcmaster-epg lod --variant two_grids --species ascaris_suum --matrix pig --probability 0.5
mcmaster-epg lod --variant two_grids --species ascaris_suum --matrix pig --probability 0.95
mcmaster-epg lod --variant whole_chamber --species ascaris_suum --matrix pig --probability 0.5
mcmaster-epg lod --variant whole_chamber --species ascaris_suum --matrix pig --probability 0.95
mcmaster-epg lod --variant flotation_slide --species ascaris_suum --matrix pig --probability 0.5
mcmaster-epg lod --variant flotation_slide --species ascaris_suum --matrix pig --probability 0.95
```

**In the web app.** Browser application → Detection limit (`#lod`) → Counting factor → Egg loss and dispersion → Probability of detection → Draw the detection curve → Calculate.

**Expected result.** Without a profile, the Poisson limit of the nominal method:

*Output of example E06:*

```text
$ mcmaster-epg lod --variant one_grid --probability 0.95
299.6 EPG detected with probability 0.95
```

With a built-in profile, the limit from the detection curve fitted to the spiked samples, with its interval and the published LOD:

*Output of example E07:*

```text
$ mcmaster-epg lod --variant whole_chamber --species toxocara_canis
25.1 EPG detected with probability 0.5 (95% CI 14.2 to 37.2), curve fitted to spiked samples; published LOD 25 EPG
```

The four counting variants for *Ascaris suum* in pig faeces, at probabilities 0.5 and 0.95 ([Fig. 5](#figure-5)):

*Output of example E08h:*

```text
$ mcmaster-epg lod --variant one_grid --species ascaris_suum --matrix pig --probability 0.5
50.4 EPG detected with probability 0.5 (95% CI 31.9 to 70.3), curve fitted to spiked samples; published LOD 50 EPG
$ mcmaster-epg lod --variant one_grid --species ascaris_suum --matrix pig --probability 0.95
319.6 EPG detected with probability 0.95 (95% CI 226.8 to 557.3) (extrapolated), curve fitted to spiked samples; published LOD 50 EPG
```

*Output of example E08i:*

```text
$ mcmaster-epg lod --variant two_grids --species ascaris_suum --matrix pig --probability 0.5
18.0 EPG detected with probability 0.5 (95% CI 6.7 to 31.7), curve fitted to spiked samples; published LOD 25 EPG
$ mcmaster-epg lod --variant two_grids --species ascaris_suum --matrix pig --probability 0.95
233.8 EPG detected with probability 0.95 (95% CI 152.3 to 483.8), curve fitted to spiked samples; published LOD 25 EPG
```

*Output of example E08j:*

```text
$ mcmaster-epg lod --variant whole_chamber --species ascaris_suum --matrix pig --probability 0.5
13.5 EPG detected with probability 0.5 (95% CI 6.2 to 18.6), curve fitted to spiked samples; published LOD 15 EPG
$ mcmaster-epg lod --variant whole_chamber --species ascaris_suum --matrix pig --probability 0.95
37.8 EPG detected with probability 0.95 (95% CI 27.4 to 68.3), curve fitted to spiked samples; published LOD 15 EPG
```

*Output of example E08k:*

```text
$ mcmaster-epg lod --variant flotation_slide --species ascaris_suum --matrix pig --probability 0.5
25.7 EPG detected with probability 0.5 (95% CI 15.2 to 37.0), curve fitted to spiked samples; published LOD 25 EPG
$ mcmaster-epg lod --variant flotation_slide --species ascaris_suum --matrix pig --probability 0.95
133.8 EPG detected with probability 0.95 (95% CI 96.2 to 205.8), curve fitted to spiked samples; published LOD 25 EPG
```

The limits fall as the volume read grows, from one grid to the whole chamber. The LOD95 of one grid lies above the highest spiking level and is marked "(extrapolated)".

> [!NOTE]
> The Poisson limit assumes no egg loss and is lower than the observed one. Built-in profiles take the limits from the detection curve fitted to the share of positive spiked samples; calibrated profiles from the count model fitted to the raw counts; entered parameters from the count model with the entered recovery and k. Limits above 300 eggs/g are extrapolations.

<a id="figure-5"></a>

![Rising detection curve against EPG on a logarithmic axis, with LOD50 and LOD95 markers for one grid, two grids, whole chamber and flotation slide.](figures/fig05-detection-curve.svg)

**Figure 5.** *Probability of detection.* Probability that a single whole-chamber examination finds at least one egg of *Ascaris suum* in pig faeces, against the true EPG on a logarithmic axis, from the built-in profile (examples E08a to E08g). Markers show LOD50 and LOD95 of the four counting variants (examples E08h to E08k).

Open in the web app: [Open the Detection limit form](https://maciejkochanowski.github.io/mcmaster-epg/#lod)

### D2. Plan replicates for a target precision

**Purpose.** Determine how many independent preparations give the coefficient of variation (CV) you need at the expected EPG.

**Action.** Give the expected EPG, the counting variant, the target CV and the profile.

**Command.**

```bash
mcmaster-epg plan 150 --variant whole_chamber --cv 0.2 --species toxocara_canis
```

**In the web app.** Browser application → Replicates (`#plan`) → Expected EPG → Counting factor → Target coefficient of variation → Egg loss and dispersion → Calculate.

**Expected result.** The number of replicate counts, with the recovery and k of the count model used:

*Output of example E09:*

```text
$ mcmaster-epg plan 150 --variant whole_chamber --cv 0.2 --species toxocara_canis
13 replicate count(s) for CV 0.2 at 150 EPG (recovery 0.40, dispersion k 4.4, built-in)
```

The number follows from CV = sqrt((1/mean + 1/k) / n), with the mean count recovery × EPG / factor.

> [!NOTE]
> The replicates are separate preparations (step A6). Without a profile the plan assumes Poisson counts and no egg loss, and then gives fewer replicates than needed when eggs are lost or preparations differ.

Open in the web app: [Open the Replicates form](https://maciejkochanowski.github.io/mcmaster-epg/#plan)

## E. Sequential reading protocol

Some laboratories read a sample in stages and stop at the first stage with eggs. The record of such a reading is a stage and a count. mcmaster-epg analyses the record with the functions of `mcmaster_epg.protocol` and with the *Sequential reading* form of the browser application; there is no command-line subcommand.

### E1. Read in stages and record the stage

**Purpose.** Use the larger volumes only for samples that are negative on the grids, and keep the record that the analysis needs.

**Action.** Read the two grids. If they hold eggs, record stage 1 and the count. If not, read the whole chamber of the same filling; if it holds eggs, record stage 2 and the count. If not, read a flotation slide prepared from the suspension (step A4); record stage 3 and the count, or *negative* if it holds no eggs ([Fig. 6](#figure-6)).

**In the web app.** Browser application → Sequential reading (`#sequential`).

**Expected result.** One record per sample: stage 1, 2 or 3 with its count, or negative.

> [!NOTE]
> The stored value count × factor does not replace the record; keep the stage and the count (step A5). The stages need not be the Raynaud variants: other variant names or method profiles can be passed to `SequentialProtocol`.

<a id="figure-6"></a>

![Flow chart of the three reading stages, two grids, whole chamber and flotation slide, with example records and their EPG intervals.](figures/fig06-sequential-flow.svg)

**Figure 6.** *Sequential reading protocol.* The two grids are read first (stage 1); if they hold no eggs, the whole chamber of the same filling (stage 2); if it holds none, a flotation slide (stage 3). The EPG and its exact interval are computed from the record (stage, count) and use the zeros of the earlier stages. The example boxes show records of example E19, analysed with the built-in profiles of *Ascaris suum* in pig faeces.

Open in the web app: [Open the Sequential reading form](https://maciejkochanowski.github.io/mcmaster-epg/#sequential)

### E2. Estimate EPG and its exact interval from the record

**Purpose.** Estimate the EPG from the record without the bias of the stopping rule.

**Action.** Build the protocol from the profiles of your egg type and faeces, `SequentialProtocol(species=..., matrix=...)`, and call `sequential_epg(stage, count, protocol)`; stage 0 or `"negative"` stands for no eggs. The estimate uses the zeros of the earlier stages.

**Command.**

```bash
python docs/protocol/tools/sequential_example.py
```

**In the web app.** Browser application → Sequential reading (`#sequential`) → What to compute: EPG from a record → Parasite: Ascaris suum, Faeces: pig → Stage at which the reading stopped → Eggs counted at that stage → Confidence level → Calculate.

**Expected result.** For the built-in profiles of *Ascaris suum* in pig faeces the session prints p and the three factors, then four records with the estimate, the interval and the stored value count × factor, followed by the quantities used in steps E3 and E4:

<details><summary>Output of example E19 (35 lines)</summary>

```text
$ python docs/protocol/tools/sequential_example.py
>>> from mcmaster_epg import (SequentialProtocol, sequential_epg, protocol_lod,
...                           protocol_detection, stage_detection, stage_probabilities,
...                           recorded_epg_bias, reconstruct_record, check_record)
>>> pig = SequentialProtocol(species="ascaris_suum", matrix="pig")
>>> pig.p, pig.factors
(0.4087740166577692, (50.0, 15.0, 7.0))
>>> r = sequential_epg(1, 3, pig)
>>> round(r.epg), round(r.ci_low, 1), round(r.ci_high, 1), r.recorded_epg
(149, 19.9, 637.6, 150.0)
>>> r = sequential_epg("whole_chamber", 5, pig)
>>> round(r.epg), round(r.ci_low, 1), round(r.ci_high, 1), r.recorded_epg
(101, 9.4, 396.2, 75.0)
>>> r = sequential_epg(2, 12, pig)
>>> round(r.epg), round(r.ci_low, 1), round(r.ci_high, 1), r.recorded_epg
(243, 48.6, 746.3, 180.0)
>>> r = sequential_epg(0, 0, pig)
>>> round(r.epg, 1), round(r.ci_low, 1), round(r.ci_high, 1)
(0.0, 0.0, 70.8)
>>> {k: round(v[0], 1) for k, v in protocol_lod(pig).items()}
{'lod50': 9.3, 'lod95': 40.8}
>>> round(protocol_detection(25, pig), 3), round(stage_detection(25, pig)["two_grids"], 3)
(0.843, 0.383)
>>> {k: round(float(v), 3) for k, v in stage_probabilities(25, pig).items()}
{'stage_1': 0.396, 'stage_2': 0.313, 'stage_3': 0.135, 'negative': 0.157}
>>> recorded_epg_bias([10, 25, 50, 100], pig).round(2)
array([0.48, 0.32, 0.18, 0.07])
>>> b = reconstruct_record(150, pig)
>>> b.stage, b.count, round(b.weight, 3)
(1, 3, 0.997)
>>> check_record(1160, pig).flags
('not_a_multiple',)
>>> c = check_record(180, pig)
>>> c.flags, round(c.best.p_grids_zero, 4)
(('implausible',), 0.0018)
```

</details>

The estimate differs from the stored value because it uses the zeros of the earlier stages and corrects for egg loss through the profiles. The lower limit of a stage-2 record rises with its count.

> [!WARNING]
> The coverage of the interval holds over all records of the protocol together, not for each stage: a record of a stage that is rare at the true EPG can be missed more often than conf. The estimate is biased upwards at low EPG; near the limit of detection read the interval, not the estimate alone.

Open in the web app: [Open the Sequential reading form](https://maciejkochanowski.github.io/mcmaster-epg/#sequential)

### E3. Describe the detection of the whole protocol

**Purpose.** Know how often the protocol finds eggs, and at which stage.

**Action.** `protocol_lod(protocol)` gives LOD50 and LOD95 of the whole protocol; `protocol_detection(epg, protocol)` the probability that any stage finds eggs; `stage_detection(epg, protocol)` that of each stage read alone; `stage_probabilities(epg, protocol)` the share of samples that stop at each stage.

**In the web app.** Browser application → Sequential reading → What to compute: Detection limits of the protocol, or Detection at a given EPG → True EPG values → Calculate.

**Expected result.** In the output of step E2, `protocol_lod` gives the LOD50 and LOD95 of the protocol, and the pair printed after `protocol_detection` compares the whole protocol with the two grids read alone at 25 EPG: the protocol detects eggs in a much larger share of samples. The stage probabilities at the same EPG sum to one with the negative share. [Figure 7](#figure-7) shows these shares over the range of EPG.

> [!NOTE]
> The limits of detection of the protocol use the count model, not a detection curve fitted to the protocol; the grids are part of the chamber and do not enter them.

<a id="figure-7"></a>

![Stacked shares of the three stages and of negative results against EPG, with a line for detection by the two grids alone.](figures/fig07-sequential-detection.svg)

**Figure 7.** *Detection by the sequential protocol.* Share of samples that stop at stage 1 (two grids), stage 2 (whole chamber) or stage 3 (flotation slide), or remain negative, against the true EPG, for the built-in profiles of *Ascaris suum* in pig faeces (example E22). The line shows detection by the two grids read alone.

### E4. Assess stored values: bias and record checks

**Purpose.** Evaluate legacy data stored as count × factor and screen them for recording errors.

**Action.** `recorded_epg_bias(epg_values, protocol)` gives the relative bias of the stored value; `reconstruct_record(value, protocol)` the most likely stage and count behind it, with its weight; `check_record(value, protocol)` flags values that are no multiple of any factor (`not_a_multiple`), that disagree with the stage, or that are implausible (`implausible`), for example many eggs in the chamber while the grids were empty, to which the model gives the probability (1 − p)<sup>count</sup>.

**In the web app.** Browser application → Sequential reading → What to compute: Check a stored value (count × factor) → Stored value → Stage at which the reading stopped (or unknown) → Calculate.

**Expected result.** In the output of step E2 the relative bias of the stored value is positive and shrinks as the EPG rises. `reconstruct_record(150, pig)` returns the most likely stage and count with a weight close to one; `check_record(1160, pig)` returns `not_a_multiple`; and `check_record(180, pig)`, twelve eggs in the chamber with empty grids, returns `implausible` together with the probability that all twelve eggs lay outside the grids.

> [!NOTE]
> A flag means a recording error or a different method. It is a screening threshold, not a test with a controlled error rate.

### E5. State p and test its influence

**Purpose.** Make the assumption about the share p explicit and see how much a conclusion depends on it.

**Action.** By default p is derived from the profiles as factor ratio × recovery ratio: 0.4088 (*A. suum*, pig faeces), 0.3 (nominal profiles). If the grids hold a different share of the chamber's eggs in your laboratory, give it explicitly, for example `SequentialProtocol(species="ascaris_suum", matrix="pig", p=0.3)`, and repeat the analysis at both ends of a plausible range of p.

**In the web app.** Browser application → Sequential reading → Advanced options → Share of the chamber's eggs on the grids (leave empty to derive it from the profiles).

**Expected result.** The same record analysed at two or more values of p. A conclusion that changes between them depends on p and should be reported with that caveat.

> [!NOTE]
> The package does not estimate p from data. Recommended values and ranges of p for each built-in combination, estimated from the 2013 data and the literature, are given in the package README (Validation) and in `validation/PROTOCOL_P_REPORT.md`. A p that differs from the true share lowers the coverage of the interval.

## F. Herds

Steps F1 to F5 estimate herd-level quantities from one count per animal and plan the number of animals to examine.

### F1. Prepare one count per animal

**Purpose.** Provide data that meet the assumptions of the herd analysis.

**Action.** Examine each animal once, independently of the others, with one procedure and one method profile. Keep the negative animals: every herd quantity is computed from all animals examined. Enter the counts on the command line, or give a text file or a CSV column `counts` with `--file`.

**In the web app.** Browser application → Herd (`#herd`) → Eggs counted, one value per animal (or the field *Or a file of counts*).

**Expected result.** A list of non-negative integers, one per animal, zeros included.

> [!NOTE]
> The example file `docs/protocol/data/animals_example.csv` holds the counts of the herd example below; it is synthetic.

Open in the web app: [Open the Herd form](https://maciejkochanowski.github.io/mcmaster-epg/#herd)

### F2. Run the herd analysis

**Purpose.** Estimate the apparent prevalence, the mean EPG and the share of animals at or above treatment thresholds.

**Action.** Give the counts, the method and one or more thresholds with `--threshold`. The gamma-model intervals of small herds are calibrated by a parametric bootstrap (200 bootstrap herds below 60 animals); `--seed` and `--n-boot` control it, and `--json` prints the full record.

**Command.**

```bash
mcmaster-epg herd 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 2 4 5 6 7 8 11 18 22 --variant whole_chamber --species ascaris_suum --matrix pig --threshold 50 150
mcmaster-epg herd --file docs/protocol/data/animals_example.csv --variant whole_chamber --species ascaris_suum --matrix pig --threshold 50 150
```

**In the web app.** Browser application → Herd (`#herd`) → Fill in example, or enter the counts → Counting factor → Egg loss and dispersion → EPG thresholds → Calculate (up to about a minute).

**Expected result.** Four blocks: positives and apparent prevalence; mean EPG; limits without assumptions; the gamma aggregation model.

*Output of example E15:*

```text
$ mcmaster-epg herd 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 2 4 5 6 7 8 11 18 22 --variant whole_chamber --species ascaris_suum --matrix pig --threshold 50 150
30 animals, 10 positive (33.3%, 95% CI 17.3% to 52.8%)
Mean EPG 57 (95% CI 19 to 274), factor 20.3; aggregation between animals k 0.14
Without assumptions about the distribution of EPG among animals:
  infected (any eggs): at least 17.3%; McMaster counts give no upper limit
  true EPG >= 50: 1.6% to 67.3% of animals (95% CI; detection at 50 EPG 0.92)
  true EPG >= 150: 0.0% to 59.9% of animals (95% CI; detection at 150 EPG 1.00)
Gamma aggregation model (negative binomial between animals; intervals calibrated by a parametric bootstrap, 200 herds):
  infected 35.4% (17.1% to 100.0%); mean EPG of infected 160, shape 1.59
  true EPG >= 50: 29.3% (12.8% to 51.2%)
  true EPG >= 150: 15.1% (4.1% to 35.5%)
```

The form with `--file` reads the same counts from the example file and prints identical output (example E15b).

> [!NOTE]
> The bootstrap lengthens the run; for a given seed the result is reproducible.

Open in the web app: [Open the Herd form](https://maciejkochanowski.github.io/mcmaster-epg/#herd)

### F3. Read the herd output

**Purpose.** Interpret each block of the output together with its assumptions.

**Action.** Read the four blocks of the output of step F2 in order.

**Positives.** The number and share of positive animals, with an exact binomial interval.

**Mean EPG.** Corrected for egg loss (mean count × factor / recovery), with a negative binomial profile-likelihood interval, the corrected factor and the aggregation k between animals.

**Limits without assumptions** about the distribution of EPG among animals: a lower limit for infection and, for each threshold, the range of the share of animals at or above it, with the detection at the threshold. These limits hold for every distribution and are therefore wide.

**Gamma aggregation model.** Estimates and intervals of the same quantities, narrower but valid only as far as the model holds.

**In the web app.** Browser application → Herd → Show tables → Calculate; the result card draws the ranges and the model intervals ([Fig. 8](#figure-8)).

**Expected result.** The limits without assumptions are wide because one McMaster count cannot place an animal near the threshold on one side of it. The gamma-model intervals lie inside them when the model fits. Without assumptions infection has no upper limit, and under the model its interval often extends to all animals (step F4).

> [!NOTE]
> Report both: the limits without assumptions state what the counts alone establish; the model adds precision only as far as it holds.

<a id="figure-8"></a>

![Chart of herd results: apparent prevalence, mean EPG, and for two EPG thresholds the wide ranges without assumptions beside the narrower gamma-model intervals.](figures/fig08-herd.svg)

**Figure 8.** *Herd result.* A synthetic herd of thirty animals, one whole-chamber count each, analysed with the built-in profile of *Ascaris suum* in pig faeces (example E16): apparent prevalence and mean EPG with their intervals, and the share of animals at or above 50 and 150 EPG, as limits without assumptions (ranges) and under the gamma aggregation model (estimates with intervals).

### F4. Check the model and the warnings

**Purpose.** Recognise when a result rests on an assumption that the data do not support.

**Action.** Read every warning line. A *WARNING* from the goodness-of-fit test means that the counts do not fit the gamma model: rely on the limits without assumptions. A line beginning *Nominal method* means that no profile was given: the limits for thresholds are too narrow and the mean EPG too low. An upper limit of 100% for prevalence is expected: negative results never exclude that all animals are infected.

**Command.**

```bash
mcmaster-epg herd 0 0 1 5 12 --variant whole_chamber
```

**Expected result.** Without a profile the output ends with the nominal-method warning:

*Output of example E21:*

```text
$ mcmaster-epg herd 0 0 1 5 12 --variant whole_chamber
5 animals, 3 positive (60.0%, 95% CI 14.7% to 94.7%)
Mean EPG 54 (95% CI 13 to 706), factor 15.0; aggregation between animals k 0.42
Without assumptions about the distribution of EPG among animals:
  infected (any eggs): at least 14.7%; McMaster counts give no upper limit
Gamma aggregation model (negative binomial between animals; intervals calibrated by a parametric bootstrap, 200 herds):
  infected 76.8% (22.5% to 100.0%); mean EPG of infected 70, shape 0.78
Nominal method (no egg loss, Poisson): give --species, --profile or --recovery; otherwise the limits for thresholds are too narrow and the mean EPG too low
```

> [!NOTE]
> The model check detects strongly bimodal herds but not every departure from the gamma distribution; compare the model with the limits without assumptions.

### F5. Determine the survey size

**Purpose.** Determine how many animals to examine so that at least one positive is found when a given share of the herd is at or above a given EPG.

**Action.** Give the share of animals to detect (`--prevalence`), the EPG threshold and the profile.

**Command.**

```bash
mcmaster-epg survey --variant whole_chamber --species toxocara_canis --prevalence 0.1 --threshold 50
mcmaster-epg survey --profile lab.json --prevalence 0.1 --threshold 200
```

**In the web app.** Browser application → Survey size (`#survey`) → Counting factor → Egg loss and dispersion → Prevalence to detect → EPG threshold → Calculate.

**Expected result.** The number of animals and the lowest detection at the threshold within the parameter ranges, for a built-in profile:

*Output of example E17:*

```text
$ mcmaster-epg survey --variant whole_chamber --species toxocara_canis --prevalence 0.1 --threshold 50
48 animals: a positive is found with probability 0.95 if at least 10% of the herd has 50 EPG or more (detection at 50 EPG at least 0.62)
```

and for the calibrated profile of step B3:

*Output of example E14:*

```text
$ mcmaster-epg survey --profile lab.json --prevalence 0.1 --threshold 200
42 animals: a positive is found with probability 0.95 if at least 10% of the herd has 200 EPG or more (detection at 200 EPG at least 0.69)
```

> [!NOTE]
> No distribution of EPG among the animals is assumed. The number is n = ln(1 − conf) / ln(1 − fraction × s<sub>1</sub>(t)), with s<sub>1</sub>(t) the probability that an animal at the threshold gives a positive count, taken at the least favourable end of the 95% parameter range.

Open in the web app: [Open the Survey size form](https://maciejkochanowski.github.io/mcmaster-epg/#survey)

## G. Reporting and citing

Report results so that they can be recomputed, reused and cited.

### G1. Export the results

**Purpose.** Keep complete, machine-readable results and pass them to other tools.

**Action.** Add `--json` to `epg` and `herd`; `batch` prints CSV; `calibrate --report` writes a Markdown report. In the browser use Download TXT, Download JSON, Download results.csv, Download profile (JSON), Download report (Markdown) and Printable report (print or save as PDF from the browser). For faecal egg count reduction tests and hierarchical models pass `total_count` and `cf_total`, the raw count and correction factor of the WAAVP 2023 guideline [\[11\]](#8-references), to `eggCounts` (`rawCounts = TRUE`, `preCF`), `bayescount` or fecrt.com; `eggCounts` needs an integer factor.

**Command.**

```bash
mcmaster-epg epg 6 --variant whole_chamber --species toxocara_canis --json
```

**In the web app.** Browser application → any result card → Copy, Download TXT, Download JSON or Printable report.

**Expected result.** The complete record of step C2 as JSON:

<details><summary>Output of example E04 (43 lines)</summary>

```json
$ mcmaster-epg epg 6 --variant whole_chamber --species toxocara_canis --json
{
  "profile": "toxocara_canis, dog, whole chamber (Kochanowski et al. 2013)",
  "variant": "whole_chamber",
  "species": "toxocara_canis",
  "matrix": "dog",
  "total_count": 6,
  "readings": 1,
  "positive": true,
  "factor_nominal": 15.0,
  "cf_total": 15.0,
  "epg_nominal": 90.0,
  "epg_nominal_ci": [
    33.02841380236277,
    195.89211033778028
  ],
  "conf": 0.95,
  "factor_corrected": 46.0,
  "correction_source": "published factor",
  "dispersion_k": 4.364355807022221,
  "epg_corrected": 276.0,
  "epg_corrected_ci": [
    79.88608403898716,
    1248.7298316344466
  ],
  "quantitative_range": [
    150,
    300
  ],
  "within_quantitative_range": true,
  "published_lod": 25,
  "lod50": 25.112448262575686,
  "lod50_ci": [
    14.222337904654978,
    37.24993786644834
  ],
  "lod95": 154.1815022450933,
  "lod95_ci": [
    110.99225350994526,
    240.04530524958327
  ],
  "lod95_extrapolated": false
}
```

</details>

`total_count` × `cf_total` equals `epg_nominal`.

> [!NOTE]
> The printable report holds the inputs, the equivalent command, the result, the program output, the versions of mcmaster-epg, Pyodide and Python, the date and time and the citation. Nothing of it is stored by the page.

### G2. Record what is needed to reproduce the result

**Purpose.** Allow the result to be recomputed exactly.

**Action.** Record the package version (`python -c "import mcmaster_epg; print(mcmaster_epg.__version__)"`), the profile (the built-in combination, or the profile file itself), the exact command line or form inputs, the confidence level and, for `herd`, the seed and the number of bootstrap herds (`--seed`, `--n-boot`).

**In the web app.** Browser application → any result card → Printable report (inputs, equivalent command and versions).

**Expected result.** A record from which another analyst obtains identical output.

> [!NOTE]
> The examples of this protocol were run with the versions stated at its beginning; their outputs are stored with their commands in `docs/protocol/outputs/`.

### G3. Cite the software, the method and the protocol

**Purpose.** Give credit and make the analysis traceable.

**Action.** Cite the software [\[2\]](#8-references), the method paper [\[1\]](#8-references) and this protocol.

**Software.** Kochanowski M, Dąbrowska J. mcmaster-epg, version 1.1.0. Zenodo; 2026. [https://doi.org/10.5281/zenodo.24662026](https://doi.org/10.5281/zenodo.24662026) (concept DOI; resolves to the latest version).

**Method.** Kochanowski M, Dąbrowska J, Karamon J, Cencek T, Osiński Z. Analysis of the accuracy and precision of the McMaster method in detection of the eggs of *Toxocara* and *Trichuris* species (Nematoda) in dog faeces. Folia Parasitologica 2013; 60(3): 264–272. [https://doi.org/10.14411/fp.2013.030](https://doi.org/10.14411/fp.2013.030)

**Protocol.** Kochanowski M, Dąbrowska J. Eggs per gram by the McMaster method with exact confidence limits, correction for egg loss and herd-level estimation: a laboratory and computational protocol, version 1.0. protocols.io; 2026. DOI \[to be assigned on publication\].

**In the web app.** Browser application → footer → How to cite.

**Expected result.** A methods section that names the software version, the method profile and this protocol.

> [!NOTE]
> The concept DOI of the software resolves to the latest version; state the version actually used (step G2).

## 6. Anticipated results

A correct run with the versions stated at the beginning reproduces the captured outputs of this protocol (`docs/protocol/outputs/`), which were produced by the package itself. Read them as follows.

**Single samples.** The exact interval of a single count is wide and asymmetric (E01): at small counts it spans a severalfold range that the point estimate hides. With a built-in profile (E02) the corrected EPG exceeds the nominal one by the ratio of the empirical to the nominal factor, and its interval is wider still, because it includes egg loss and the variation between preparations. LOD95 lies well above LOD50, reflecting the shallow detection curve of the spiked samples. Replicate readings that disagree as strongly as in E03 are flagged by the index of dispersion.

**Profiles.** The built-in profiles (E10a to E10p) differ by counting variant and egg type: recovery is lowest for the flotation slide and, among the chamber variants, for *Toxocara canis*, and dispersion ranges from strong overdispersion to Poisson counts. The calibration example (E12, E12b) recovers the simulated recovery within its interval, detects overdispersion, and shows a slope of log mean count on log level close to 1; its count-model limits of detection are the ones used later (E13).

**Sequential protocol.** For the built-in *Ascaris suum* pig profiles (E19) the whole protocol detects eggs in a much larger share of samples than the two grids alone; stored values overstate low EPG on average; and a stored value that cannot arise from the protocol, or would be very unlikely, is flagged.

**Herds.** In the herd example (E15) the limits without assumptions for the share of animals at or above each threshold are wide, the gamma model gives narrower intervals inside them, and under the model the interval for infection extends to all animals. Without a profile (E21) the output warns that the nominal method was used.

The pattern of the built-in profiles is consistent with the observations of the reference study, in which eggs tended to accumulate in the central part of the chamber, in the grids; the tube variant gave the lowest numbers of *Trichuris* eggs; the detection of *Toxocara* eggs in the chamber was about half of that assumed by Raynaud, that of *Ascaris* close to Raynaud's assumptions [\[1\]](#8-references).

**Table 6.** Anticipated results.

| Step | Artefact | A correct result | Examples |
|---|---|---|---|
| [A1](#a1-prepare-the-suspension) to [A6](#a6-prepare-replicates-independently) | Record sheet | One row per reading: sample, variant or stage, raw count, replicate; no product count × factor alone. |  |
| [B1](#b1-use-a-built-in-profile) | Printed built-in profile | Factor, recovery with its 95% range, k with its 95% range, LOD50 and LOD95 with intervals. | E10o |
| [B2](#b2-enter-parameters-from-a-publication) | Entered profile `paper.json` | The parameters as entered; corrected factor marked "entered recovery". | E11 |
| [B3](#b3-calibrate-from-spiked-samples) | `lab.json`, `lab.md` | Estimates with profile-likelihood intervals; linearity, overdispersion and detection-curve checks; observed and predicted values agree at every level. | E12, E12b |
| [B4](#b4-use-and-share-the-profile) | Result with `--profile` | Corrected factor marked "calibrated recovery"; interval includes the calibrated k. | E13 |
| [C1](#c1-epg-with-exact-confidence-limits) | Nominal EPG | Point estimate with an exact, asymmetric 95% interval; the volume form and the Python library give the same values. | E01, E05, E20 |
| [C2](#c2-correct-for-egg-loss) | Corrected EPG | Corrected EPG above the nominal one, with a wider interval that includes k; LOD50 and LOD95 with intervals and the published LOD. | E02, E04 |
| [C3](#c3-combine-replicate-readings) | Pooled replicate result | Pooled EPG; index of dispersion with its p-value and, when p is small, the statement that the interval is too narrow. | E03 |
| [C5](#c5-analyse-many-samples) | `results.csv` | One row per sample with all fields of `epg --json`. | E18 |
| [D1](#d1-determine-lod50-and-lod95) | LOD50 and LOD95 | Poisson limit below the fitted one; limits falling from one grid to the whole chamber; extrapolated values marked. | E06, E07, E08h to E08k |
| [D2](#d2-plan-replicates-for-a-target-precision) | Number of replicates | An integer number of independent preparations for the target CV. | E09 |
| [E2](#e2-estimate-epg-and-its-exact-interval-from-the-record) to [E4](#e4-assess-stored-values-bias-and-record-checks) | Analysis of sequential records | Estimate, interval and stored value per record; protocol LOD50 and LOD95; detection of protocol and grids; flags for impossible or implausible stored values. | E19 |
| [F2](#f2-run-the-herd-analysis) to [F4](#f4-check-the-model-and-the-warnings) | Herd result | Positives with an exact interval; corrected mean EPG; ranges without assumptions; gamma-model estimates; warnings where they apply. | E15, E21 |
| [F5](#f5-determine-the-survey-size) | Survey size | An integer number of animals and the detection at the threshold. | E17, E14 |
| [G1](#g1-export-the-results), [G2](#g2-record-what-is-needed-to-reproduce-the-result) | Exported files and reproducibility record | JSON record, CSV, report and versions sufficient to recompute the result. | E04 |

## 7. Troubleshooting

**Table 7.** Troubleshooting: messages and their causes.

| Symptom | Cause | Fix | Example |
|---|---|---|---|
| `error: give --variant, --multiplier, --counted-ml or --profile` | No counting factor was given. | Give the counting variant, a multiplier or the volume read, or a profile file that contains its own factor. | T01 |
| `error: give only one of --profile, --species or --recovery/--k` | Two sources of egg loss and dispersion were given. | Choose one: a profile file, a built-in combination, or entered parameters. | T02 |
| `error: ... was not validated; validated: ascaris_suum in dog or pig, the others in dog` | The combination of egg type and faeces is not part of the reference study, for example *T. canis* in pig faeces. | Use a validated combination, enter published parameters (step B2) or calibrate the procedure (step B3). | T03 |
| `batch` stops with `error: give --variant, ...` although the file has a `variant` column | Method options given on the command line apply to all rows and then need a factor on the command line too; they are not combined with the columns of the file. | Give the method either in the file (columns `variant`, `species`, `matrix`) or on the command line for all rows (a factor with an optional profile), not both. If both are complete, `batch` stops with a message naming the line. | T04 |
| `Index of dispersion ... readings vary more than counting error; the interval is too narrow` | Replicate readings differ more than Poisson counting error explains: between-preparation variation, or preparations made differently. | Analyse with a profile that includes k (step C2); check the preparation of the replicates (step A6). | E03 |
| A *WARNING* line in the herd output | The goodness-of-fit test rejects the gamma aggregation model, for example in a bimodal herd. | Rely on the limits without assumptions; report the model results, if at all, with this caveat. |  |
| `Nominal method (no egg loss, Poisson): give --species, --profile or --recovery ...` | The herd was analysed without a method profile. | Give a built-in combination, a profile file or entered parameters; otherwise the limits for thresholds are too narrow and the mean EPG too low. | E21 |
| `(extrapolated)` after a limit of detection, or `lod95_extrapolated: true` | The limit lies above the highest spiking level of the profile (300 eggs/g for the built-in profiles). | Treat the value as an extrapolation; for a supported value calibrate with higher spiking levels (step B3). |  |
| Fat or debris on the surface of the suspension obscures the chamber, for example with diarrhoeal faeces of suckling piglets | In such faeces a fat fraction floats to the surface of the flotation solution and reduces visibility in the chamber, as the reference study notes in its Discussion [\[1\]](#8-references). | The built-in profiles were obtained with faeces of solid consistence. For other faeces follow your laboratory SOP and calibrate the procedure (step B3); the reference study mentions centrifugation with Percoll as a way to increase detection in such samples. |  |
| Few or no *Trichuris* eggs on the flotation slide | In the reference study the tube gave the lowest numbers of *Trichuris* eggs, which the authors relate to the high specific gravity of these eggs and the less effective flotation in the high column of solution [\[1\]](#8-references). | Read the whole chamber, which gave the best limit of detection, sensitivity and precision in the reference study; for the slide report the corrected EPG (step C2). |  |
| Very wide intervals | Small counts; low recovery (flotation slide, *T. canis*); small k; uncertain profile parameters; for herds, the limits without assumptions are wide by construction. | Read a larger volume (whole chamber), prepare replicates (step D2), calibrate with more samples near the limit of detection (step B3), and for herds compare with the gamma model where it fits. |  |
| The upper limit of prevalence of infection is 100% | An animal with a very low EPG is almost always negative, so negative counts never exclude infection of all animals. | Expected behaviour. Report the lower limit and the shares of animals at or above meaningful thresholds. |  |
| The 95% interval of k from the example calibration does not contain the value used to simulate the file | A 95% interval misses its true value in about one study in twenty; this draw is such a case. | None needed. The other intervals of the example contain their true values. |  |
| The browser application takes long to start, or `herd` and `calibrate` run for a long time | The first visit downloads the Python runtime; the herd bootstrap and the calibration are computationally heavy (10 to 20 s at the first visit; up to a minute for the herd bootstrap or calibrate). | Wait, or use Stop and rerun; later visits use the browser cache. For long series use the command line. |  |
| A form field rejects a number such as 0,95 | Form fields need a decimal point. | Type 0.95. In CSV files of spiked samples a decimal comma is accepted, and comma, semicolon or tab may separate the columns. |  |
| The browser application does not start without an internet connection | The page downloads the Python runtime from cdn.jsdelivr.net. | Use the command line or the Python library offline; for a local copy of the runtime on a local host see `web/README.md`. |  |

The messages of these examples, as printed:

*Output of example T01:*

```text
$ mcmaster-epg epg 3
usage: mcmaster-epg [-h]
                    {epg,lod,plan,herd,survey,batch,calibrate,profile} ...
mcmaster-epg: error: give --variant, --multiplier, --counted-ml or --profile
```

*Output of example T02:*

```text
$ mcmaster-epg epg 3 --variant two_grids --species toxocara_canis --recovery 0.5
usage: mcmaster-epg [-h]
                    {epg,lod,plan,herd,survey,batch,calibrate,profile} ...
mcmaster-epg: error: give only one of --profile, --species or --recovery/--k
```

*Output of example T03:*

```text
$ mcmaster-epg epg 3 --variant whole_chamber --species toxocara_canis --matrix pig
usage: mcmaster-epg [-h]
                    {epg,lod,plan,herd,survey,batch,calibrate,profile} ...
mcmaster-epg: error: toxocara_canis in pig faeces, whole_chamber, was not validated; validated: ascaris_suum in dog or pig, the others in dog
```

*Output of example T04:*

```text
$ mcmaster-epg batch docs/protocol/data/samples_example.csv --species ascaris_suum --matrix pig
usage: mcmaster-epg [-h]
                    {epg,lod,plan,herd,survey,batch,calibrate,profile} ...
mcmaster-epg: error: give --variant, --multiplier, --counted-ml or --profile
```

## 8. References

1. Kochanowski M, Dąbrowska J, Karamon J, Cencek T, Osiński Z (2013). Analysis of the accuracy and precision of the McMaster method in detection of the eggs of *Toxocara* and *Trichuris* species (Nematoda) in dog faeces. Folia Parasitologica 60(3): 264–272. [https://doi.org/10.14411/fp.2013.030](https://doi.org/10.14411/fp.2013.030) *Laboratory procedure, spiking design and the data behind the built-in profiles.*
2. Kochanowski M, Dąbrowska J (2026). mcmaster-epg, version 1.1.0. Zenodo (concept DOI; resolves to the latest version). [https://doi.org/10.5281/zenodo.24662026](https://doi.org/10.5281/zenodo.24662026) *The software of this protocol.*
3. Gordon H, Whitlock H (1939). A new technique for counting nematode eggs in sheep faeces. J Sci Ind Res 12: 50–52. As given in the reference list of Kochanowski et al. (2013). *The McMaster method.*
4. Raynaud JP (1970). Etude de l'efficacité d'une technique de coproscopie quantitative pour le diagnostic de routine et le controle des infestations parasitaires des bovins, ovins, equines et porcins. Ann Parasitol Hum Comp 45: 321–342. Title as given in the reference list of Kochanowski et al. (2013), which abbreviates the journal as Ann. Parasitol. (Paris). *Origin of the modification and of the nominal factors.*
5. Torgerson PR, Paul M, Lewis FI (2012). The contribution of simple random sampling to observed variations in faecal egg counts. Vet Parasitol 188(3–4): 397–401. [https://doi.org/10.1016/j.vetpar.2012.03.043](https://doi.org/10.1016/j.vetpar.2012.03.043) *Index-of-dispersion test for replicate readings.*
6. Wilrich C, Wilrich PT (2009). Estimation of the POD function and the LOD of a qualitative microbiological measurement method. J AOAC Int 92(6): 1763–1772. [https://doi.org/10.1093/jaoac/92.6.1763](https://doi.org/10.1093/jaoac/92.6.1763) *Complementary log-log detection model; slope 1 of the detection curve.*
7. Amadesi A, Bosco A, Rinaldi L, Cringoli G, Claerebout E, Maurelli MP (2020). Cattle gastrointestinal nematode egg-spiked faecal samples: high recovery rates using the Mini-FLOTAC technique. Parasit Vectors 13: 230. [https://doi.org/10.1186/s13071-020-04107-0](https://doi.org/10.1186/s13071-020-04107-0) *Literature data on the share p of eggs on the grids.*
8. Bosco A, Maurelli MP, Ianniello D, Morgoglione ME, Amadesi A, Coles GC, Cringoli G, Rinaldi L (2018). The recovery of added nematode eggs from horse and sheep faeces by three methods. BMC Vet Res 14: 7. [https://doi.org/10.1186/s12917-017-1326-7](https://doi.org/10.1186/s12917-017-1326-7) *Literature data on the share p of eggs on the grids.*
9. Grandi G, Vadlejch J, Höglund J (2025). Comparative evaluation of an AI-based counting system (OvaCyte™) and the McMaster counting method for quantification of strongyle eggs in sheep faeces. Vet Parasitol 338: 110533. [https://doi.org/10.1016/j.vetpar.2025.110533](https://doi.org/10.1016/j.vetpar.2025.110533) *Literature study examined for p (grids only).*
10. Fülleborn F (1921). Über die Wanderung von Ascaris und Nematodenlarven im Körper und intrauterine Ascarisinfektion. Arch Schiffs- u Tropenhyg 25: 146–149. As given in the reference list of Kochanowski et al. (2013). *Double flotation used to confirm that the faeces of the reference study were free of eggs.*
11. Kaplan RM, et al. (2023). World Association for the Advancement of Veterinary Parasitology (W.A.A.V.P.) guideline for diagnosing anthelmintic resistance using the faecal egg count reduction test in ruminants, horses and swine. Vet Parasitol 318: 109936. [https://doi.org/10.1016/j.vetpar.2023.109936](https://doi.org/10.1016/j.vetpar.2023.109936) *Raw count and correction factor passed to reduction tests.*

## 9. Keywords

McMaster; faecal egg count; eggs per gram; limit of detection; veterinary parasitology; prevalence; partial identification; method validation; calibration; sequential reading; herd survey; egg loss

## 10. Changelog of the protocol

- **Version 1.0 (2026-11-30), for mcmaster-epg 1.1.0**: First version, written for mcmaster-epg 1.1.0.

## Appendix. Sources of the stated values

Every laboratory or numeric value stated in the text, with the file or publication it is taken from. Program output is captured, not typed: docs/protocol/outputs/MANIFEST.json.

**Table 8.** Register of stated values.

| Value stated | Value | Source |
|---|---|---|
| Faeces per sample | 2 g | factors.py docstring and FAECES\_G; data.py docstring; README introduction |
| Flotation solution per sample | 28 ml | factors.py docstring and FLOTATION\_ML; data.py docstring; README introduction |
| Flotation solution | saturated magnesium sulphate solution (MgSO<sub>4</sub>) | data.py docstring; Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265) |
| Nominal factors (one grid, two grids, whole chamber, flotation slide) | 100, 50, 15, 7 | RAYNAUD\_FACTORS and data.RAYNAUD\_MULTIPLIER (Raynaud 1970 via Kochanowski et al. 2013); README |
| Volume of the suspension | 30 ml | factors.geometric\_factor docstring |
| Suspension per gram of faeces | 15 ml per gram | factors.geometric\_factor docstring |
| Volume of the whole chamber | 1.5 ml | factors.py CHAMBER\_ML and docstring; README, Whole-chamber factor |
| Volume of the flotation tube | 14 ml | factors.py docstring; Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265) |
| Waiting time before reading the flotation slide | 20 min | factors.py docstring; Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265) |
| Volume read implied, one grid | 0.15 ml | NOMINAL\_COUNTED\_ML |
| Volume read implied, two grids | 0.30 ml | NOMINAL\_COUNTED\_ML |
| Volume read implied, whole chamber | 1.0 ml | NOMINAL\_COUNTED\_ML; README, Whole-chamber factor |
| Published whole-chamber factors | 46 (*T. canis*), 28 (*Trichuris* spp.), 21 (*A. suum*) | EMPIRICAL\_WHOLE\_CHAMBER\_FACTORS; README, Output |
| Nominal factor, one grid | 100 | RAYNAUD\_FACTORS |
| Published LOD (eggs/g), one grid, *T. canis*, dog faeces | 250 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), one grid, *Trichuris* spp., dog faeces | 100 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), one grid, *A. suum*, dog faeces | 100 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), one grid, *A. suum*, pig faeces | 50 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Nominal factor, two grids | 50 | RAYNAUD\_FACTORS |
| Published LOD (eggs/g), two grids, *T. canis*, dog faeces | 100 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), two grids, *Trichuris* spp., dog faeces | 50 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), two grids, *A. suum*, dog faeces | 25 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), two grids, *A. suum*, pig faeces | 25 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Nominal factor, whole chamber | 15 | RAYNAUD\_FACTORS |
| Published LOD (eggs/g), whole chamber, *T. canis*, dog faeces | 25 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), whole chamber, *Trichuris* spp., dog faeces | 15 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), whole chamber, *A. suum*, dog faeces | 15 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), whole chamber, *A. suum*, pig faeces | 15 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Nominal factor, flotation slide | 7 | RAYNAUD\_FACTORS |
| Published LOD (eggs/g), flotation slide, *T. canis*, dog faeces | 25 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), flotation slide, *Trichuris* spp., dog faeces | 100 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), flotation slide, *A. suum*, dog faeces | 25 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Published LOD (eggs/g), flotation slide, *A. suum*, pig faeces | 25 | `data.LIMIT_OF_DETECTION` of the package; Table 4 of Kochanowski et al. (2013) |
| Geometric factor of the whole chamber | 10 | factors.py, comment on NOMINAL\_COUNTED\_ML (1.5 ml chamber: geometric factor 10); README, Whole-chamber factor |
| Underestimation by the nominal slide factor | about five- to nine-fold | README, Flotation slide |
| Effective factor of the flotation slide | 38 to 65 | README, Flotation slide |
| Spiking levels of the reference study | 15, 25, 50, 100, 150, 200, 250, 300 eggs/g; 20 replicates | data.py comments (Table 4 of the paper) |
| Bootstrap of the herd intervals | 200 bootstrap herds below 60 animals | README, Herds; CHANGELOG |
| Highest spiking level of the built-in profiles | 300 eggs/g | README, Limits |
| Confidence levels stored for the sequential protocol | 0.90, 0.95, 0.975 (sequential\_epg); 0.95, 0.975, 0.9875 (protocol\_lod) | README, Sequential reading protocol, Limits |
| Validation: published tables reproduced | 16 of 16 | README, Validation; validation/REPORT.md |
| Validation: detection curve not rejected | 16 of 16 | README, Validation; validation/REPORT.md |
| Dispersion k found for *Toxocara canis* | 4.4 | README, Validation (dispersion found for Toxocara canis) |
| Validation: mean coverage of the Poisson interval | 74% | README, Validation; validation/REPORT.md, section 6 |
| Validation: coverage of the calibration intervals | 94.4% to 98.0% | README, Validation (eight levels of 20 samples); validation/CALIBRATION\_REPORT.md |
| Validation: coverage of the herd limits without assumptions | 99.7% | README, Validation; validation/HERD\_REPORT.md |
| Validation: exact coverage of the sequential interval | 0.954 | README, Sequential reading protocol, Validation of the intervals; validation/PROTOCOL\_REPORT.md |
| Share p estimated from published spiking studies | 0.3072 to 0.3240 | README, Validation (share p); validation/PROTOCOL\_P\_REPORT.md |
| Specific gravity of the flotation solution | 1.28 | data.py docstring (saturated magnesium sulphate, specific gravity 1.28); Kochanowski et al. 2013, Discussion |
| Ratio of faeces to flotation solution | 1:14 | Kochanowski et al. 2013, Discussion (ratio of Raynaud's modification) |
| One half of the chamber | 24 mm × 21 mm | Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265); geometry confirmed by the author |
| Engraved grid of one half | 10 mm × 10 mm | factors.py docstring; Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265) |
| Magnification of the microscope | 100× | Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265) |
| Waiting time before reading the chamber | 3 min | factors.py docstring; Kochanowski et al. 2013, Folia Parasitologica 60: 264-272, Materials and Methods (p. 265) |
| Saline for the egg suspensions | 0.9% NaCl | Kochanowski et al. 2013, Materials and Methods (p. 265) |
| Storage temperature of the egg suspensions | 4 °C | Kochanowski et al. 2013, Materials and Methods (p. 265) |
| Lowest Python version | 3.10 | pyproject.toml |
| Lowest NumPy version | 1.22 | pyproject.toml |
| Lowest SciPy version | 1.8 | pyproject.toml |
| Run times of the browser application | 10 to 20 s at the first visit; up to a minute for the herd bootstrap or calibrate | README, Run in the browser |
| Precision of the recovery by calibration design | 8 levels × 20 samples: recovery about ±12%; 5 levels × 10 samples: about ±21% | README, Your own method |
| Simulated calibration example | 60 samples, 6 levels from 25 to 800 eggs/g, 10 each, factor 50, true recovery 0.6, k = 6 | examples/README.md |
| Share p of the chamber's eggs on the grids, derived | 0.4088 (*A. suum*, pig faeces), 0.3 (nominal profiles) | README, Sequential reading protocol and Validation |
| Geometry of the chamber | the chamber has two halves, left and right; each half (24 mm × 21 mm) carries one engraved grid of 10 mm × 10 mm and the field of that half outside the grid. One grid is the engraved grid of one half; two grids are the engraved grids of both halves; the whole chamber is every field of both halves, inside and outside the grids | Kochanowski et al. 2013, p. 265; confirmed by the author |
| Specific gravities and dilution | saturated magnesium sulphate solution of specific gravity 1.28; specific gravity of the eggs: *Toxocara* 1.10, *Ascaris* 1.13, *Trichuris* 1.15; ratio of faeces to solution 1:14 as in Raynaud's modification | Kochanowski et al. 2013, Discussion |
| Steps not stated in the reference study | sieving or filtering, homogenisation or mixing, centrifugation of the tube, storage of the faeces and details of the filling technique are not stated | Kochanowski et al. 2013, Materials and Methods |
| Preparation and reading of the samples | 28 ml of saturated magnesium sulphate solution were added to 2 g of faeces; the chamber or the tube was filled with the suspension, the tube until a convex meniscus formed, with a cover slip on top; the chamber was examined after 3 min and the tube after 20 min; eggs were counted at 100× magnification in one grid, two grids, the whole chamber and on the flotation slide | Kochanowski et al. 2013, p. 265 |
| Preparation of the egg doses | each dose was prepared by counting the eggs individually in a drop of about 0.1 ml of saline on a slide; the eggs were rinsed into the faecal sample with flotation solution, the rinsing volume was subtracted from the 28 ml, and the slide was re-examined to make sure that all eggs had been removed | Kochanowski et al. 2013, p. 265 |
| Observations of the reference study | eggs tended to accumulate in the central part of the chamber, in the grids; the tube variant gave the lowest numbers of *Trichuris* eggs; the detection of *Toxocara* eggs in the chamber was about half of that assumed by Raynaud, that of *Ascaris* close to Raynaud's assumptions | Kochanowski et al. 2013, Discussion |
