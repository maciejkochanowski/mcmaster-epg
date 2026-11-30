# Architecture

## Overview

`mcmaster-epg` is a Python package (3.10 or later; NumPy and SciPy only) for the
McMaster egg count method. It turns counts into eggs per gram (EPG) with exact
confidence limits, corrects for egg loss, gives limits of detection, and
analyses herds from one count per animal. Everything a calculation needs to
know about a procedure is held in a `MethodProfile` (factor, recovery,
dispersion k, parameter ranges, detection data). Profiles are built in, entered
by hand or calibrated from spiked samples. Results are plain dataclasses,
dicts and floats; the command line (`mcmaster-epg`) is a thin layer over the
same functions.

---

## Module Structure

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    subgraph Entry["Entry points"]
        CLI["cli, __main__"]
        INIT["__init__ (exports)"]
    end

    subgraph Analysis["Analysis"]
        REPORT["report"]
        HERD["herd"]
        PROTO["protocol"]
        CAL["calibrate"]
    end

    subgraph Models["Models"]
        PROF["profile"]
        DET["detection"]
        CNT["counts"]
        CMCI["count_model_ci"]
    end

    subgraph Base["Counting basics"]
        CORE["core"]
        EPG["epg"]
        FAC["factors"]
    end

    subgraph Tables["Published data"]
        DATA["data"]
        VD["validation_data"]
    end

    CLI --> CORE
    CLI --> HERD
    CLI --> CAL
    CLI --> REPORT
    CLI --> PROF
    CLI --> FAC
    INIT --> PROTO
    REPORT --> EPG
    REPORT --> PROF
    HERD --> PROF
    PROTO --> PROF
    CAL --> PROF
    CAL --> DET
    CAL --> CNT
    PROF --> DET
    PROF --> CNT
    PROF --> CMCI
    PROF --> FAC
    DET --> FAC
    CNT --> FAC
    DET --> VD
    CNT --> VD
    PROF --> VD
    REPORT --> VD
    CORE --> EPG

    style PROTO fill:#1e90ff,stroke:#1565c0,color:#fff
```

`protocol` is the newest module (blue). It imports only `profile`; `epg` and
`factors` reach it through the profile objects (see below). Its interval
construction was replaced in this version (estimate order, hull on a grid,
consistent parameter corners); its public API did not change.

### Module Reference

| Module | Layer | Purpose | Key exports |
| --- | --- | --- | --- |
| `core.py` | Counting basics | Simple calculator: EPG from a count and a factor, Poisson limits, nominal detection limit, replicate planning | `epg`, `epg_ci`, `detection_limit`, `replicates_for_cv` |
| `epg.py` | Counting basics | EPG from raw counts with exact Poisson and negative binomial limits, replicate pooling, dispersion test | `estimate_epg`, `poisson_interval`, `negative_binomial_interval`, `dispersion_test` |
| `factors.py` | Counting basics | Multiplication factors of Raynaud's modification (100, 50, 15, 7), geometric factors, published whole-chamber factors | `raynaud_factor`, `geometric_factor`, `RAYNAUD_FACTORS`, `VARIANTS` |
| `data.py`, `validation_data.py` | Published data | Reference values and tables of Kochanowski et al. (2013) | constants |
| `counts.py` | Models | Negative binomial count model (recovery, k) fitted to the published count summaries | `fitted_counts` |
| `detection.py` | Models | Detection curves and LOD50/LOD95 fitted to spiked-sample data | `fit_curve`, `lod`, `pod`, `fitted_limits` |
| `count_model_ci.py` | Models | Bootstrap percentiles of recovery and k for the built-in profiles | table |
| `profile.py` | Models | `MethodProfile`: factor, recovery, k, ranges, detection data; built-in, manual, saved and loaded profiles | `MethodProfile`, `builtin_profile`, `manual_profile`, `nominal_profile`, `load_profile` |
| `calibrate.py` | Analysis | Calibration of a profile from one's own spiked samples, with a report | `calibrate`, `read_spiked` |
| `report.py` | Analysis | One result record for one sample (nominal and corrected EPG, limits of detection) | `interpret`, `interpret_profile` |
| `herd.py` | Analysis | Herd results from one count per animal: mean EPG, fraction at or above a threshold, aggregation model, survey size | `summarise_herd`, `fraction_above`, `animals_needed` |
| `protocol.py` | Analysis | Sequential reading protocol (two grids, whole chamber, flotation slide): record likelihood, EPG and estimate-ordered exact limits, protocol LOD, record checks | `SequentialProtocol`, `sequential_epg`, `protocol_lod`, `check_record`, `reconstruct_record` |
| `cli.py`, `__main__.py` | Entry points | Command line (`epg`, `lod`, `plan`, `batch`, `calibrate`, `profile`, `herd`, `survey`) | `main` |
| `__init__.py` | Entry points | Public names of the package | |

---

## How `protocol.py` uses the other modules

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    FAC["factors.raynaud_factor"] -->|"nominal factor 50, 15, 7"| BP["profile.builtin_profile"]
    BP -->|"MethodProfile x 3"| SP["SequentialProtocol"]
    SP -->|"factors, recovery, k,<br/>ranges(level)"| FN["sequential_epg,<br/>protocol_lod,<br/>stage_probabilities"]
    SP -->|"p = (f2/f1)(rG/rC)<br/>or given"| FN
    NBI["epg.negative_binomial_interval"] -.->|"bound for stage 1 limits,<br/>no ranges (tested)"| FN

    style SP fill:#1e90ff,stroke:#1565c0,color:#fff
    style FN fill:#1e90ff,stroke:#1565c0,color:#fff
```

- **`profile.py`** is the only import. `SequentialProtocol` resolves its three
  stages with `builtin_profile(variant, species, matrix)` (cached) or takes
  `MethodProfile` objects as they are, and reads `factor`, `recovery`, `k`,
  `has_ranges` and `ranges(level)` from them. The grid profile enters only
  through p and its factor; the chamber and slide profiles give the count
  models.
- **`factors.py`** supplies the nominal factors 50, 15 and 7: `builtin_profile`
  calls `raynaud_factor(variant)`, and the protocol takes the values from
  `profile.factor`. It does not import `factors.py` itself.
- **`epg.py`** is not imported. Its `negative_binomial_interval`, scaled by
  f1/rG, is the reference for the stage 1 interval: without parameter ranges
  both protocol limits are at most the closed form and within about 1% of it
  for g >= 3 (checked in `tests/test_protocol.py`). The plain interval
  `estimate_epg(count, factor)` of the stored value is the comparison in the
  coverage study (see "Validation of the protocol").

---

## Function Call Graph

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    SE["sequential_epg()"] --> NR["_normalise_record"]
    SE --> LIM["_limits (cached)"]
    LIM --> PT["_point_theta"]
    LIM --> CORN["_corner_thetas"]
    LIM --> MLE["_mle"]
    LIM --> HULL["_hull"]
    LIM --> NEG["_negative_upper"]
    HULL --> MLE
    HULL --> THR["_thresholds"]
    HULL --> UT["_upper_tail"]
    HULL --> LT["_lower_tail"]
    UT --> NB["_nb_cdf, _nb_sf, _z_sf"]
    LT --> NB
    UT --> LP["_log_pgf0"]
    LT --> LP
    NEG --> ROOT["_root"]
    NEG --> LP
    MLE --> ROOT

    LODF["protocol_lod()"] --> ROOT
    LODF --> LP

    style SE fill:#1e90ff,stroke:#1565c0,color:#fff
    style LIM fill:#1e90ff,stroke:#1565c0,color:#fff
    style CORN fill:#1e90ff,stroke:#1565c0,color:#fff
    style HULL fill:#1e90ff,stroke:#1565c0,color:#fff
    style NEG fill:#1e90ff,stroke:#1565c0,color:#fff
    style THR fill:#1e90ff,stroke:#1565c0,color:#fff
    style UT fill:#1e90ff,stroke:#1565c0,color:#fff
    style LT fill:#1e90ff,stroke:#1565c0,color:#fff
    style NB fill:#1e90ff,stroke:#1565c0,color:#fff
```

The interval chain (blue) was rewritten in this version; the helpers of the
earlier stagewise-order inversion (`_upper_prob`, `_lower_prob`,
`_limits_one`, `_z`, `_means`) no longer exist.

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    SPR["stage_probabilities()"] --> LZ["_log_zeros"]
    PD["protocol_detection()"] --> LZ
    ER["expected_recorded_epg()"] --> LZ
    RB["recorded_epg_bias()"] --> ER
    RL["record_likelihood()"] --> LL["_log_likelihood"]

    CR["check_record()"] --> CAND["_candidate"]
    CAND --> MLE2["_mle"]
    CAND --> LL
    RR["reconstruct_record()"] --> CR
```

These functions are unchanged. Entry points are the public functions at the
top of each chain. `_limits` is cached on `(protocol, stage, count, conf)`.

### Function Reference

| Function | Purpose | Changed in this version |
| --- | --- | --- |
| `SequentialProtocol` | The three stages (variant names or profiles), p (given or derived), labels, factors, parameter ranges; `p_range` is informational and not used for the interval corners | docstring only |
| `sequential_epg` | MLE and exact confidence interval for a record (stage, count); `method` is "exact, estimate order" | interval and docstring |
| `_limits` | Cached (estimate, lower, upper): tails alpha/2 at the point set, or alpha/4 at every corner set with ranges; min/max envelope; defensive guard that the estimate lies inside | yes |
| `_corner_thetas` | Consistent corner sets (rC, kC, rS, kS, p) at level 1 - alpha/2: up to 32 with a derived p (p computed at each corner from its rG and rC), up to 16 with an explicit p | yes |
| `_hull` | Interval of a positive record at one parameter set: acceptance set {U > t and D > t} scanned on 1001 points of log(EPG) (window x/1000 to 1000x, doubled when needed), hull, ends refined with `brentq` | new |
| `_thresholds` | Count thresholds per stage for "estimate >= x" and "estimate <= x" (ties within 1e-9 relative; the observed stage uses its exact count) | new |
| `_upper_tail`, `_lower_tail` | U(lam) = P(estimate >= x) and D(lam) = P(estimate <= x) as sums of at most three closed-form tails, vectorised over lam | new |
| `_negative_upper` | Upper limit of the negative record, root of P(C=0) P(S=0) = tail | new (same values as before) |
| `_nb_cdf`, `_nb_sf`, `_z_sf` | Negative binomial and Poisson tails (`betainc`, `pdtr`, `pdtrc`), vectorised; `_z_sf` = P(G = 0, C > c) | vectorised / new |
| `_mle` | Point estimate of a record at a parameter set | no |
| `protocol_lod` | LOD50 and LOD95 of the whole protocol from the count model | no |
| `stage_probabilities`, `protocol_detection`, `stage_detection` | Probability of each outcome, of a positive record, and of each stage alone | no |
| `expected_recorded_epg`, `recorded_epg_bias` | Mean and relative bias of the stored `count x factor` | no |
| `record_likelihood` | Likelihood of a record at a given EPG (building block for herd analysis) | no |
| `check_record`, `reconstruct_record` | Candidate readings behind a stored value, likelihood weights, flags | no |

---

## Data Flow

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    In["record: stage and count"] --> Norm["Validate stage, count, conf"]
    Norm --> Rng{{"Profiles with<br/>ranges?"}}
    Rng -- no --> Pt["Point set,<br/>tail alpha/2"]
    Rng -- yes --> Cor["Consistent corners at<br/>1 - alpha/2, tail alpha/4"]
    Pt --> Neg{{"Negative<br/>record?"}}
    Cor --> Neg
    Neg -- yes --> NU["Root of<br/>P(C=0)P(S=0) = tail"]
    Neg -- no --> Ord["Estimate x and count<br/>thresholds per stage"]
    Ord --> Grid["U, D on a log grid;<br/>hull of U > t, D > t"]
    Grid --> Ref["Refine ends<br/>with brentq"]
    NU --> Env["Envelope: min lower,<br/>max upper over sets"]
    Ref --> Env
    Env --> Out["SequentialResult"]

    style Cor fill:#1e90ff,stroke:#1565c0,color:#fff
    style Ord fill:#1e90ff,stroke:#1565c0,color:#fff
    style Grid fill:#1e90ff,stroke:#1565c0,color:#fff
    style Ref fill:#1e90ff,stroke:#1565c0,color:#fff
```

Validity does not depend on the tails being monotone in lam: for an ordered
outcome T with S(x) = P(T >= x), P(S(T) <= t) <= t, so the true EPG falls
outside the acceptance set with probability at most 2t, and the hull only
enlarges the set. With known parameters the coverage is therefore at least
conf for every true EPG, over all records together (not conditional on the
stage). The final guard `min(lo, est)`, `max(hi, est)` is defensive only.

---

## Validation of the protocol

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    SB["helios.sbatch,<br/>case protocol"] --> RPV["run_protocol_validation.py"]
    RPV --> EN["Exact enumeration<br/>(scipy.stats)"]
    RPV --> DR["Draws in the main<br/>process, fixed seeds"]
    RPV --> POOL["Pool: bootstraps and<br/>interval tables"]
    POOL --> API["sequential_epg,<br/>estimate_epg"]
    POOL --> BCM["bootstrap_count_model"]
    EN --> REP["PROTOCOL_REPORT.md"]
    DR --> REP
    API --> REP

    style RPV fill:#1e90ff,stroke:#1565c0,color:#fff
    style SB fill:#1e90ff,stroke:#1565c0,color:#fff
    style REP fill:#1e90ff,stroke:#1565c0,color:#fff
```

| File | Purpose | Depends on |
| --- | --- | --- |
| `validation/run_protocol_validation.py` | Coverage study of `sequential_epg`: designs K (known parameters), R (ranges, truth at the point values), C (ranges, truth at the corners, exact), B (ranges, truth from a fresh bootstrap per replicate), P (analysis p against true p), N (stored value `count x factor` with `estimate_epg`); criteria C1 to C12 in section 0 of the report | public API only: `SequentialProtocol`, `sequential_epg`, `estimate_epg`, `expected_recorded_epg`, `recorded_epg_bias`, `counts.bootstrap_count_model`, `counts.fitted_counts`, `validation_data` |
| `validation/PROTOCOL_REPORT.md` | Report of a run with `SIM_SCALE=4` (80 000 replicates per cell in K and R, 200 000 in B, 1000 bootstrap refits per profile) | generated |
| `validation/helios.sbatch` | Cluster job; `VALIDATIONS=protocol` selects the study | |

The exact part enumerates every record with probability of at least 1e-13
independently of the package; the simulated part draws all random numbers in
the main process (one generator per cell), and the pool evaluates only
deterministic functions, so the report is the same for any number of
processes. Environment: `SIM_SCALE` (default 1), `PROTOCOL_N_BOOT` (default
1000), `WORKERS`, `PROTOCOL_OUT`.

---

## Studies of the protocol intervals

Three further scripts study the intervals of `sequential_epg`: the full chain
with profiles estimated from simulated spiking studies (S1), the share p of
the chamber's eggs in the grids (S2), and other interval constructions (S3).
They read the package and never change it. Blue nodes are new in this
version.

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    SB["helios.sbatch cases<br/>chain, pest, intervals"]

    subgraph Harness["validation/"]
        CH["S1 chain study"]
        PE["S2 p study"]
        IV["S3 interval comparison"]
        COM["protocol_study_common"]
        LIT["literature helpers"]
    end

    subgraph Package["mcmaster_epg (read only)"]
        PRO["protocol"]
        CNT["counts"]
        PRF["profile"]
        VD["validation_data"]
        FAC["factors"]
    end

    SB --> CH
    SB --> PE
    SB --> IV
    CH --> COM
    PE --> COM
    IV --> COM
    PE --> LIT
    COM --> PRO
    COM --> CNT
    COM --> PRF
    COM --> VD
    CH --> PRO
    CH --> CNT
    PE --> PRO
    PE --> CNT
    PE --> FAC
    IV --> PRO
    CH --> R1["chain report"]
    PE --> R2["p report"]
    IV --> R3["intervals report"]

    style CH fill:#1e90ff,stroke:#1565c0,color:#fff
    style PE fill:#1e90ff,stroke:#1565c0,color:#fff
    style IV fill:#1e90ff,stroke:#1565c0,color:#fff
    style COM fill:#1e90ff,stroke:#1565c0,color:#fff
    style SB fill:#1e90ff,stroke:#1565c0,color:#fff
    style R1 fill:#1e90ff,stroke:#1565c0,color:#fff
    style R2 fill:#1e90ff,stroke:#1565c0,color:#fff
    style R3 fill:#1e90ff,stroke:#1565c0,color:#fff
```

| File | Purpose | Uses from the package (read only) | New in this version |
| --- | --- | --- | --- |
| `validation/protocol_study_common.py` | Shared building blocks (not a script): the truths of the studies; simulation of field records and of a spiking study in the 2013 design (8 levels x 20, grids on the same fillings as the chamber or on their own); the fit of a simulated study as the built-in profiles are fitted, and its profiles with bootstrap percentile ranges; exact enumeration of the records (`scipy.stats` only, independent of the package); three interval constructions for a record: E (the package's estimate-ordered construction with the tail and rectangle levels as arguments), W (Wilks profile likelihood) and LR (likelihood-ratio ordered, on a log grid of 3500 points up to 60000 EPG, censored limits flagged); the exact coverage of an interval table; report helpers | `SequentialProtocol`; private helpers of `protocol` (`_point_theta`, `_corner_thetas`, `_mle`, `_hull`, `_negative_upper`, `_P_CAP`), so that E is the package's own construction; `counts.fit_count_model`, `K_POISSON`; `profile.MethodProfile`; `validation_data.LEVELS`, `N_REPLICATES` | yes |
| `validation/run_protocol_chain_validation.py` | S1: per simulated study, fit the three profiles (1000 bootstrap refits each), build the protocol with the derived p, and compute exact and Monte Carlo coverage and width of the current interval (E0) and of the study-only options E2 to E5, W0 and W3 at six true EPG values; decision rule fixed before the run; criteria CH1 to CH8 | `SequentialProtocol`, `sequential_epg` (equality check CH1), `protocol` helpers, `counts.bootstrap_count_model`, `validation_data` | yes |
| `validation/run_protocol_p_validation.py` | S2: p from the recovery ratio (paired bootstrap, the package's `p_range`, independent bootstraps), from the grid positives among the chamber-positive fillings (conditional likelihood, bootstrap with the chamber refitted) and a marginal composite for comparison; literature estimates; recommendation rule; calibration of the bootstrap intervals; exact coverage of three analyses over the true p; criteria P1 to P8 | `SequentialProtocol` (`p`, `p_range`), `protocol._point_theta`, `_corner_thetas`, `counts.bootstrap_count_model`, `fitted_counts`, `validation_data.positives`; `factors.NOMINAL_COUNTED_ML`, `CHAMBER_ML`, `RAYNAUD_FACTORS` (the reference values of p, 0.3 from the nominal factors and 0.2 from the volumes); from `validation/literature/`: `fit_summary.fit`, `fit_summary.bootstrap`, `run_literature_validation.designs` | yes |
| `validation/run_protocol_interval_comparison.py` | S3: E, W, LR and the calibrated Ec, Wc, Lc (one constant each, by bisection) without ranges (five protocols, 128 true EPG values) and with the built-in ranges (four protocols, point and four corner truths, 48 values); coverage by stage, width, Monte Carlo check; criteria I1 to I9 | `sequential_epg` (equality check I1), `protocol._point_theta`, `_corner_thetas`, `_mle` | yes |
| `validation/PROTOCOL_CHAIN_REPORT.md`, `PROTOCOL_P_REPORT.md`, `PROTOCOL_INTERVALS_REPORT.md` | Reports of Helios runs with `SIM_SCALE=4` (chain job 27075966, p job 27085859, a rerun with the same numbers as job 27082954, intervals job 27082954), copied unchanged | generated | yes |
| `validation/helios.sbatch` | Cases `chain`, `pest`, `intervals` (chain in a job of its own; observed run times in the comments) | | cases added |

The harness depends on private helpers of `protocol.py`. Their use is checked,
not assumed: CH1 (S1) and I1 (S3) require the harness interval E at the
package's settings to equal `sequential_epg` within 1e-9 (relative) for the
standard records, with and without ranges. A change of those helpers needs
the studies to be run again. Every random number comes from a
`SeedSequence` with a fixed root (2029, 2030, 2031), BLAS runs one thread per
process, and the pools return tasks in order (`imap`), so a report does not
depend on the number of processes. Environment: `SIM_SCALE`, `WORKERS`,
`CHAIN_CONFS`, `CHAIN_N_BOOT`, `CHAIN_OUT` (S1), `PEST_OUT` (S2),
`INTERVALS_FAST`, `INTERVALS_OUT` (S3).

### Data flow of one study in S1

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    T["True parameters<br/>(rC, kC, rS, kS, p)"] --> V["Simulate spiking study<br/>8 levels x 20"]
    V --> F["Fit grids, chamber,<br/>slide (ln-moments)"]
    F --> B["Bootstrap refits,<br/>percentile ranges"]
    B --> DP{{"Derived p<br/>below 1?"}}
    DP -- no --> FL["Count as failed study"]
    DP -- yes --> PR["SequentialProtocol<br/>with these profiles"]
    PR --> EN["Enumerate records<br/>at each true EPG"]
    EN --> OP["Interval tables for<br/>E0, E2-E5, W0, W3"]
    OP --> CV["Exact coverage, width;<br/>Monte Carlo check"]
    FL --> AG["Aggregate in task order"]
    CV --> AG
```

---

## Architectural Patterns

- **Profile-centred design**: every calculation takes a `MethodProfile`
  (or a variant name that resolves to one); modules differ in what they do with
  it, not in how the method is described.
- **Exact intervals by inversion**: confidence limits are roots of tail
  probabilities found with `brentq`, never normal approximations. Where the
  outcome is not a single count (the sequential protocol), outcomes are
  ordered by their estimate and the acceptance set is scanned on a grid
  before the ends are refined, so that validity does not rest on monotone
  tails.
- **Parameter uncertainty by corners**: where profiles carry percentile ranges,
  limits are taken over the corner sets of the parameter rectangle, with half of
  1 - conf given to the parameters (herd mean, protocol).
- **Closed form first**: negative binomial tails use `scipy.special.betainc`;
  `scipy.stats` is used where probabilities are compared with the model.
- **Immutable values with caches**: profiles, protocols and results are
  value objects; expensive fits and limits are cached with `lru_cache`.

---

## Notes

- Nothing is computed at import time beyond cheap tables; fits are made on first
  use of a built-in profile.
- The protocol has no command line subcommand and no herd analysis yet.
- Validation scripts (`validation/`) and the test suite (`tests/`) sit outside
  the package; only the protocol coverage study and the three studies of the
  protocol intervals are mapped above.
