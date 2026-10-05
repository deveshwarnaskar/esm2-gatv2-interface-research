# Dockground successor cohort feasibility gate — 2026-10-05

Status: **pre-score data feasibility protocol**, not a model experiment and not a novelty claim.

## Purpose

Before any successor training, test whether the score-blind Dockground Set 2 single-chain pool contains enough matched `G+`/`G-` examples to support a bounded mechanism pilot under the physical-input rules already used for the full-backbone ProteinMPNN sensitivity.

No ProteinMPNN probability, successor probability, loss, or architecture output may enter this gate.

## Frozen source order and exposure exclusion

Use the previously generated 205-complex single-chain Dockground queue ordered only by `sha256(seed|bound_pdb)` under the frozen seed `cigat-counterfactual-dockground-set2-pilot-v0`.

The first 20 queue members used during CA/full ProteinMPNN pilot development are conservatively treated as **exposed** and are excluded from future successor train/development allocation, whether or not a particular member was ultimately scored.

The remaining 185 queue members are the only candidates in this feasibility scan.

## Physical gates

For each unexposed candidate, reuse the existing reviewed Dockground curation implementation and unchanged rules:

- model 1 is the supplied `G+` reference pose;
- choose `G-` only among the supplied alternative rigid ligand poses;
- wrong-pose ligand C-alpha RMSD at least 10 Angstrom;
- minimum all-heavy inter-chain distance at least 1.5 Angstrom for `G-`;
- rigid-fit tolerance at most 0.01 Angstrom;
- target-interface, binder-interface, and C-alpha contact counts must each remain within the frozen 0.5–1.5 reference fractions;
- at least five interface residues on each partner;
- the design mask is fixed from `G+` binder residues with any target C-alpha within 8 Angstrom;
- for full-backbone model-input plausibility, minimum inter-chain N/CA/C/O distance must be at least 1.5 Angstrom **for both `G+` and `G-`**.

No threshold may be changed after inspecting pass/fail outcomes.

## Bounded stopping rule

Process unexposed candidates in frozen queue order and stop when either:

1. **48** candidates have passed every physical gate; or
2. all 185 unexposed candidates have been exhausted.

Forty-eight is an availability target only. It is intended to leave room for subsequent family/domain screening and a train/development split; it is not a power calculation and does not guarantee 48 independent families.

## What happens after this gate

If enough physical candidates survive, perform a separate **score-blind** family/domain screen before allocating train/development data. Reuse the repository's established sequence-family logic rather than introducing a second ad-hoc homology definition. All previously exposed Dockground examples and historical validation/final-holdout anchors remain exclusion anchors.

Only after the family/domain screen and a deterministic split/stopping rule are frozen may the bounded successor mechanism pilot train. Target-identity nulls, non-interface nulls, decoy-source controls, and strict binder-only isolation remain mandatory.

## Interpretation boundary

A passing candidate is only a usable matched backbone-level pose intervention under these rules. It is **not** evidence of binding affinity, docking success, all-atom energetic realism, model usefulness, or novelty.

PR #5/#6 negative evidence remains preserved. The original PR #5 validation and final holdout are not read or scored by this gate and remain sealed for architecture selection.
