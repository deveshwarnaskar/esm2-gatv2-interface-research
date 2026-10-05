# Dockground successor family/domain gate — 2026-10-05

Status: **FAMILY GATE PASS; TRAIN/DEVELOPMENT SPLIT NOT YET FROZEN.** This is a score-blind leakage-control result, not a model result and not a novelty claim.

The screen was predeclared in `docs/DOCKGROUND_SUCCESSOR_FAMILY_SCREEN_20261005.md` and executed from commit `d58e7d01adfd3c611f58bdb8e169bd78d05b2d7e`. Its only candidate inputs were the 48 unexposed complexes that passed the preceding frozen physical-feasibility gate. No ProteinMPNN probability, successor probability, training loss, or architecture output was read.

## Frozen exclusion anchors

The screen used sequence/PDB metadata from four already-exposed sources only as exclusion anchors:

- 444-record historical catalog, canonical SHA256 `507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5`;
- locked 64-family post-release cohort, canonical payload SHA256 `6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b`;
- scored 18-family future cohort, canonical payload SHA256 `1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c`;
- all 20 Dockground queue members conservatively marked exposed during the ProteinMPNN pilot phase.

Original validation/final-holdout sequence and PDB metadata can therefore exclude a new candidate, but no original holdout model label or score is read or generated here.

## Frozen homology relation

The relation is the stronger domain-aware rule already predeclared for the future cohort: local BLOSUM62, gap open `-10`, extension `-0.5`, with either (a) at least 30% identity and 80% bilateral full-sequence coverage or (b) at least 40% identity across at least 40 aligned residues with 80% shorter-sequence and 40% longer-sequence coverage. Candidate complexes are linked transitively through either partner family. A component is removed in full if any member touches an anchor.

## Outcome

The 48 physical candidates contained 94 unique observed partner sequences. One complex (`4xs0`) was excluded because its target and binder fall in the same domain-aware sequence component. The remaining 47 complexes formed 38 transitive complex-family components.

Twelve components containing 20 records touched an exclusion anchor and were removed in full. This leaves **26 clean family components containing 27 complexes**, exceeding the predeclared minimum of 24 components. Exactly one clean component contains two complexes (`2bcn` and `4ged`); all other clean components contain one record.

The gate status is therefore `FAMILY_GATE_PASS_SPLIT_NOT_YET_FROZEN`. This permits a separate deterministic split protocol to be frozen; it does not authorize adaptive model selection on these records yet.

## Auditable counts

- Physical candidates: 48
- Candidate unique sequences: 94
- Candidate pairwise sequence comparisons: 4,371
- Unique anchor sequences: 1,014
- Candidate-anchor pair checks: 95,316
- Candidate-anchor alignments actually run after the 0.40 length-ratio prefilter: 71,243
- Within-pair homology exclusions: 1
- Complex components after the within-pair exclusion: 38
- Anchor-tainted components: 12 (20 records)
- Clean components: 26 (27 records)

## Interpretation boundary

This screen reduces known whole-chain/domain leakage against the named anchors. It does **not** prove remote structural-family independence, absence from external model pretraining, all-atom physical realism, binding affinity, binder success, target selectivity, or novelty. The original PR #5 validation/final holdout remains sealed from model selection and successor scoring.

Next: freeze a deterministic component-level train/development split, compute-only eligibility rules, counterfactual/null controls, and a prospective stop/continue criterion before the first successor optimization.
