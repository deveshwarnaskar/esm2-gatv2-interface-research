# External binder family/domain screen V2 — 2026-10-06

Status: **V2 FAMILY GATE FAILED (<5 clean binder-specific family components). No decoy geometry or sequence-model score was used.**

This screen applies the prospective rules frozen in `docs/EXTERNAL_BINDER_SOURCE_GATE_V2_20261006.md` to the score-blind source inventory at `results/external_binder_source_v2_20261006/source_inventory.json` (SHA256 `e0fa2980f22e66b63734fb7ab270ff549540e9d305408fbd0420d70e5a1aa44f`). The T050/SAbDab2 attempt remains closed and unchanged.

## Frozen exclusion rule

Each target and binder chain is screened against the same protected project anchor catalog used by the first external gate: historical train/validation/final records, the 64-family post-release cohort, the 18-family future cohort, and all 26 clean Dockground components. Historical validation/final records are exclusion anchors only; no model score or label is read.

Homology uses local BLOSUM62, gap open `-10`, extension `-0.5`, with either >=30% identity and >=80% bilateral whole-chain coverage, or >=40% identity across >=40 aligned residues with >=80% shorter-chain and >=40% longer-chain coverage. A 0.40 length-ratio prefilter is compute-only. One valid hit is sufficient to reject a record; records with no early hit are checked against every anchor.

## Source-level eligibility

The V2 inventory contains 67 Pierce cases and 1,443 DeepRank-Ab references. The predeclared complete N/CA/C/O gate removes two Pierce cases (`1E6J`, `6AL0`) and 41 DeepRank-Ab cases. Thus **1,467** records enter family screening: 65 Pierce and 1,402 DeepRank-Ab.

## Result

- Protected anchor catalog: **1,028 unique sequences** and **596 PDB IDs**.
- Anchor screen: **32,635 candidate-anchor pair checks** and **25,160 alignments** until first qualifying hit or full exhaustion.
- **1,462/1,467 records are anchor-tainted.**
- DeepRank-Ab: **1,402/1,402 tainted**. Every complete-backbone DeepRank-Ab binder chain A triggers the frozen relation to the already-protected post-release `8RZ0` antibody sequence. This is a conservative exclusion; no DeepRank docking archive is required or downloaded.
- Pierce: **60/65 tainted**, **5/65 anchor-clean**. Of the 60 tainted cases, 55 first hit `post64:8RZ0`; the remaining five are excluded by `historical_test:4ml7` (two cases), `dockground26:3mj7`, `historical_train:7bin`, or `historical_train:5o4e`.
- The five anchor-clean Pierce records are `6BPC`, `2VIS`, `4ETQ`, `6A0Z`, and `3L5W`.
- Under the same frozen relation applied among candidate chains, those five records form **one transitive family component**, not five independent families.
- Frozen V2 requirement: at least **5 clean binder-specific family components**. Observed: **1**.

The decision is therefore `V2_FAMILY_GATE_FAIL_LT5_CLEAN_COMPONENTS`.

## Interpretation

This failure is mainly a family-independence limitation created by antibody-framework/domain similarity to already protected project data, not evidence about sequence-design quality. The five Pierce survivors cannot be split into independent development/confirmation families without violating the frozen transitive-component rule.

Per the prospective gate, V2 stops before source-decoy acquisition. The ~18.1 GB DeepRank-Ab docking archive is not downloaded; AF3-AQA fallback decoys are not opened; no ProteinMPNN/LigandMPNN/RedNet/AntiFold/ESM/PST/successor output is generated. Expanding or relaxing the source/family rule after this result would require a new prospectively versioned gate.

Machine-readable audit: `manifest.json` (SHA256 `72874cc658c91d1cb2d64cba40e7bcdd76ecb73adef1a640bdacadda865a76bd`). A second run produced the same byte hash.
