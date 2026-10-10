# BindingGYM outcome-blind final-family qualification — 2026-10-11

**STATUS: `BINDINGGYM_OUTCOME_BLIND_QUALIFICATION_FAIL`. No per-assay DMS table or outcome value was opened.**

The metadata-only workflow completed successfully on GitHub Actions run `38078855626` at head `0129568f2942ba494f3114b27b7b6a74ea26901a`. Artifact `final-holdout-bindinggym-metadata-only` has ID `11680040152` and digest `sha256:570c90f0ea2bdcab3dcfdf52805a1c3d1cedec8eea91f4a6778cd95df2340181`.

Pinned public archive: BindingGYM Zenodo `10.5281/zenodo.12514160`, `input.zip` MD5 `0201755a3bbf01aaa356593de2948a27`. Only `BindingGYM.csv` was extracted. Its SHA-256 is `a3806b52d54ab5334b724127553dcf69324e0f2f550288cee9689bf6185d2d84`.

## Outcome-blind metadata result

The metadata contains 25 assay rows with columns `POI`, `DMS_id`, `DMS_filename`, `wildtype_sequence`, `chain_id`, and `pdb_file`. There are 22 unique full `wildtype_sequence` records. The largest exact repeated full-record group contains only two assay rows.

A second metadata-only check parsed each `wildtype_sequence` dictionary and grouped exact individual chain sequences across distinct DMS rows. The largest exact chain-sequence group also contains only two assays. Therefore no BindingGYM family satisfies the prospectively frozen requirement that the **exact same mutable reference sequence** be represented against at least three distinct partner/context assays.

The six KRAS-labelled rows do not rescue qualification: (1) KRAS was already used in project development and is prospectively excluded from the final-family search; and (2) the metadata uses multiple construct variants rather than one exact repeated mutable chain sequence across at least three rows.

No `Binding_substitutions_DMS/*.csv` file was opened, no `DMS_score`, fitness, affinity, ddG, Kd, or other assay outcome was inspected, and no candidate was ranked by performance.

## Decision

BindingGYM is rejected for final RA-SACT confirmation on access-regime integrity grounds, not on model performance. Continue to the already-bounded second outcome-blind candidate source. Do not weaken the exact-sequence or context-count requirements and do not reopen V50/V51 architecture search.
