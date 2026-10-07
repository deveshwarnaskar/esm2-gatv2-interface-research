# V7 PDZ target-differential objective/alignment dry run — 2026-10-08

**Status: TRAINING-ONLY DRY RUN PASSED. Model fit: NO. Held-out performance: NO. Novelty claim: NONE.**

This checkpoint executes the bookkeeping/mechanics required by `docs/TARGET_DIFFERENTIAL_RESIDUAL_ARCHITECTURE_FREEZE_20261008.md` on a byte-pinned public PDZ source before any model training. It is deliberately not a prediction result.

## Frozen source

Source: *Seven complete comparative maps of allosteric mutations in a protein family*, Nature Communications (2026), DOI `10.1038/s41467-026-71005-x`.

- Supplementary Data 2 SHA256: `28c37b49e971397c266b1c522d52a18d804c7b760a21a735f368ef7f25ae852d`
- Supplementary Data 5 SHA256: `49e3bfacb44ba4206c8dba72d6e6202e38a97a90ec0d7ce4a270ba13bb36c1cc`
- repository AA order: `ACDEFGHIKLMNPQRSTVWY`

The source paper explicitly treats `DeltaDeltaG_b < 0` as affinity-increasing. Because larger residual logits mean greater sequence preference in the frozen architecture, the predeclared source adapter for this dataset is therefore:

`measured_target_utility_shift = -DeltaDeltaG_b`.

For the same mutation measured against two targets, the corresponding measured target differential is:

`(-ddg_target_a) - (-ddg_target_b) = ddg_target_b - ddg_target_a`.

No raw assay magnitude from another study is placed on this scale.

## Dry-run checks

The executable dry run at `scripts/external_data/run_pdz_objective_dry_run_v7.py` verifies all exact shared substitutions in the two repeated-target PDZ systems.

### PSD95-PDZ2

- `1,686` exact same substitutions across CRIPT and NMDAR2A;
- all `1,686` have separate folding/abundance labels;
- zero WT-to-assayed-sequence mapping failures;
- zero repository 20-AA-index failures;
- zero target-centering failures;
- zero target-differential sign/indexing failures.

### NHERF3-PDZ1

- `2,009` exact same substitutions across DLGAP/DAP-1-labelled and UHMK1 contexts;
- all `2,009` have separate folding/abundance labels;
- zero WT-to-assayed-sequence mapping failures;
- zero repository 20-AA-index failures;
- zero target-centering failures;
- zero target-differential sign/indexing failures.

The across-target residual mean is numerically zero after centering, and the repository `target_differential_score` helper exactly reproduces the source utility-difference sign convention in this dry run.

## What this proves and does not prove

It proves only that the frozen V7 mechanism can represent the intended measured same-mutation target differential without an off-by-one position error, amino-acid-order mismatch, sign inversion, or accidental reuse of the folding label as the interaction label.

It does **not** show that the structural residual predicts the measurements, beats ProteinMPNN/full-complex inverse folding, generalizes to another family, generates a better binder, or is novel.

## Decision

`DRY_RUN_PASS_FOR_OBJECTIVE_AND_ALIGNMENT_MECHANICS_ONLY; NO_MODEL_PERFORMANCE_OR_FAMILY_GENERALIZATION_CLAIM`.

PDZ remains one family component. The next PDZ-specific gate is structure provenance/mapping from the pinned Zenodo archive, followed by a training-only structural/baseline smoke test. In parallel, the project must continue materializing the other provisional V7 family components; no full family-held-out training is authorized until the deterministic family/structure screen is frozen.
