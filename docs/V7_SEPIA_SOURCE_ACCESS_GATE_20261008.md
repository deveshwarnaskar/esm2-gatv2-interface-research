# V7 SEPIA source-access gate — 2026-10-08

**Status: `V7_SEPIA_OPEN_DATA_NO_GO`. Novelty claim: NONE. Model training: NOT AUTHORIZED from SEPIA under this checkpoint.**

This gate was evaluated before any proposed successor model was scored on SEPIA. It does not alter V5/V6 thresholds, PR #5/#6, historical validation data, or the original final holdout.

## Why SEPIA was investigated

The Synthetic Epitope Atlas (SEPIA; Altieri, Harman et al., 2026, DOI `10.64898/2026.04.17.719295`) has the strongest repeated mutation x target-panel geometry identified so far in this project. Round 2 reports 180 parent VHHs, approximately 50–100 point mutants per parent, 11,425 total VHHs, 19,982 SEPs, >26 million PPI measurements and 36,803 mutant hit interactions. The paper further reports that affinity-sensitive residues differ between different SEPs engaging the same VHH. In principle, that is well suited to distinguishing target-independent variant effects from target-specific interaction effects.

## Access verification

Fresh source checks on 2026-10-08 found:

1. The SEPIA paper and public descriptions expose aggregate statistics and methodological detail, but this audit did not locate an openly downloadable raw Round-2 mutant x SEP measurement matrix with exact mutant identities, per-pair quantitative assay values, parent/family mapping and pseudo-structure files sufficient for the frozen V7 analysis.
2. Harell Data lists `YM_1759-68: SEPIA Round 2 — De Novo SEP Designs + VHH Point Mutants x Expanded VHH Panel` as a proprietary dataset for model training/validation.
3. Harell Data describes a compute-to-data model in which proprietary datasets remain inside its secure platform rather than being downloaded by model builders.
4. A-Alpha Bio's Atlas announcement states that existing datasets are offered as licensable `Data Blocks`, and its Terms of Service describe paid access with separately agreed fees/terms.
5. A-Alpha Bio public communications invite researchers/model builders to contact them for dataset access rather than providing the raw SEPIA matrix as an unrestricted public download.

## Gate decision

For the present repository and reproducible open research workflow, **SEPIA cannot be treated as locally available training data**. The project must not infer access from paper-level row counts or use figures/aggregate tables to reconstruct the raw matrix.

Therefore:

- do not start IQDI/panel-residual model training on SEPIA;
- do not count SEPIA's >26 million measurements as available project examples;
- do not claim an independent-family validation result from SEPIA;
- do not weaken the V6 family gate to compensate for the access failure.

This is an **access/reproducibility NO-GO**, not a scientific criticism of SEPIA.

## What remains useful from SEPIA

SEPIA remains strong evidence that repeated binder-mutant x target-panel assays are experimentally feasible and scientifically informative. It also creates a mandatory prior-art/data comparator for any future claim involving panel-specific mutation effects. If a legitimate research license or compute-to-data access is later obtained, a new frozen source/terms/provenance gate is required before any model score is inspected.

## Immediate continuation after this NO-GO

Because the user requested that failed routes be preserved and the search continue, the next action is **not** to stop. The architecture search must move to the next reproducible route with public raw measurements.

Priority order:

1. search for a public repeated mutation x partner/target dataset with exact mutation identities and family mapping;
2. require the same substitution to be observed under multiple partner contexts whenever possible;
3. if no multi-family source exists, explicitly downscope from a family-generalized generative architecture to a rigorously benchmarked interaction-specific mutation model / feasibility result rather than manufacture novelty;
4. preserve the binder-only ProteinMPNN prior and 20-AA output only as a later architecture component if an eligible measured data geometry is found.

## Current project consequence

The original V6 target-differential 20-AA candidate remains **not promotable**. The strongest apparent new data route, SEPIA, is currently proprietary/licensed rather than an openly reproducible source for this repository. The next architecture decision is therefore still data-limited, not compute-limited.
