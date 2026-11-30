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
`factors` reach it through the profile objects (see below).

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
| `protocol.py` | Analysis | Sequential reading protocol (two grids, whole chamber, flotation slide): record likelihood, EPG and limits, protocol LOD, record checks | `SequentialProtocol`, `sequential_epg`, `protocol_lod`, `check_record`, `reconstruct_record` |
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
    NBI["epg.negative_binomial_interval"] -.->|"same limits for stage 1,<br/>no ranges (tested)"| FN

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
- **`epg.py`** is not imported. Its `negative_binomial_interval` is the
  reference for the stage 1 interval: without parameter ranges the two agree,
  after scaling by f1/rG (checked in `tests/test_protocol.py`).

---

## Function Call Graph

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    SE["sequential_epg()"] --> NR["_normalise_record"]
    SE --> LIM["_limits (cached)"]
    LIM --> ONE["_limits_one"]
    LIM --> CORN["_corner_thetas"]
    ONE --> MLE["_mle"]
    ONE --> UP["_upper_prob"]
    ONE --> LO["_lower_prob"]
    UP --> Z["_z, _nb_cdf, _nb_sf"]
    LO --> Z

    LODF["protocol_lod()"] --> ROOT["_root"]
    LODF --> LP["_log_pgf0"]

    SPR["stage_probabilities()"] --> LZ["_log_zeros"]
    PD["protocol_detection()"] --> LZ
    ER["expected_recorded_epg()"] --> LZ
    RB["recorded_epg_bias()"] --> ER
    RL["record_likelihood()"] --> LL["_log_likelihood"]

    CR["check_record()"] --> CAND["_candidate"]
    CAND --> MLE
    CAND --> LL
    RR["reconstruct_record()"] --> CR
```

Entry points are the public functions in the first row of each chain.
`_limits` is cached on `(protocol, stage, count, conf)`.

### Function Reference

| Function | Purpose |
| --- | --- |
| `SequentialProtocol` | The three stages (variant names or profiles), p (given or derived), labels, factors, parameter ranges |
| `sequential_epg` | MLE and exact confidence interval for a record (stage, count); with ranges, Bonferroni split between sampling and parameters |
| `protocol_lod` | LOD50 and LOD95 of the whole protocol from the count model |
| `stage_probabilities`, `protocol_detection`, `stage_detection` | Probability of each outcome, of a positive record, and of each stage alone |
| `expected_recorded_epg`, `recorded_epg_bias` | Mean and relative bias of the stored `count x factor` |
| `record_likelihood` | Likelihood of a record at a given EPG (building block for herd analysis) |
| `check_record`, `reconstruct_record` | Candidate readings behind a stored value, likelihood weights, flags |

---

## Data Flow

```mermaid
%%{init: {'theme': 'neutral'}}%%
graph TD
    In["record: stage and count"] --> Norm["Validate stage, count, conf"]
    Norm --> Rng{{"Profiles with<br/>ranges?"}}
    Rng -- no --> Pt["Point parameters"]
    Rng -- yes --> Cor["Corner sets at<br/>level 1 - alpha/2"]
    Pt --> Inv["Invert tail probabilities<br/>in stagewise order"]
    Cor --> Inv
    Inv --> Fix["Widen to contain<br/>the estimate"]
    Fix --> Out["SequentialResult"]
```

---

## Architectural Patterns

- **Profile-centred design**: every calculation takes a `MethodProfile`
  (or a variant name that resolves to one); modules differ in what they do with
  it, not in how the method is described.
- **Exact intervals by inversion**: confidence limits are roots of tail
  probabilities found with `brentq`, never normal approximations.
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
  the package and are not part of this map.
