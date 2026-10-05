# Dockground successor family/domain screen — 2026-10-05

Status: **pre-score leakage-control protocol**, not a train/development split and not a novelty claim.

## Entry condition

Run this only on the score-blind physical candidates selected by `DOCKGROUND_SUCCESSOR_COHORT_FEASIBILITY_20261005.md`. No inverse-folding or successor probability may enter family selection.

## Exclusion anchors

Treat the following already-used material as exclusion anchors:

1. the 444-record historical catalog, canonical SHA256 `507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5`; this catalog includes the original development/validation/final-holdout source records and is used only as sequence/PDB metadata, never for model scoring here;
2. the locked 64-family post-release cohort, canonical payload SHA256 `6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b`;
3. the scored 18-family domain-aware future cohort, canonical payload SHA256 `1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c`;
4. all 20 Dockground queue members exposed during CA/full ProteinMPNN pilot development, regardless of whether a particular member ultimately received a model score.

For Dockground entries, the bound PDB plus both source unbound PDB IDs are direct-overlap keys. For historical PINDER records, use the recorded PDB ID and available holo source PDB filenames as direct-overlap keys where present.

## Frozen sequence-family relation

Reuse the stronger domain-aware relation already predeclared for the future cohort in `scripts/post_release/prepare_future.py`.

Use local BLOSUM62 alignment, gap open `-10`, gap extension `-0.5`. Two chains are linked if either condition is true:

- whole-chain family: at least 30% identity over aligned residues and at least 80% aligned coverage of **both** full observed sequences; or
- embedded-domain family: at least 40% identity over at least 40 aligned residues, at least 80% coverage of the shorter sequence, and at least 40% coverage of the longer sequence.

Pairs with length ratio below 0.40 cannot meet either frozen relation and may be skipped before alignment.

This is a sequence/domain heuristic, not proof of remote-fold or evolutionary independence.

## Candidate handling

For each physically passing Dockground complex:

- extract the observed canonical target and binder sequences from the same frozen nested Dockground source archive used for physical curation;
- reject a complex whose target and binder are linked by the frozen family relation, because target identity could reveal binder labels;
- reject direct PDB overlap with any anchor;
- mark a complex anchor-overlapping if either partner is linked to any anchor chain;
- cluster all candidate complexes transitively through either partner sequence family;
- if **any** member of a candidate complex component touches an anchor, remove the **entire** component.

All comparisons, hits, exclusions, source hashes, and final clean components must be retained.

## Feasibility decision

This stage does **not** choose train/development examples.

- If at least **24 clean complex-family components** remain, the data gate may advance to a separately committed deterministic train/development split protocol.
- If fewer than 24 remain, stop and expand/change the data source. Do not weaken homology, physical-pose, or exposure thresholds to fill the cohort.

The number 24 is a minimum mechanism-development feasibility target, not a power guarantee and not an independent-confirmation claim.

## Guardrails

No model output is read during this screen. PR #5/#6 negative evidence remains preserved. The original validation/final-holdout model labels and scores are never used; their already-recorded sequence/PDB metadata act only as exclusion anchors. Passing this screen does not establish all-atom realism, affinity, binding success, target selectivity, or novelty.
