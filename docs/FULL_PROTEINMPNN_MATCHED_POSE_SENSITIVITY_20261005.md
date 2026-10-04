# Full-backbone ProteinMPNN matched-pose sensitivity — frozen before cohort scoring — 2026-10-05

Status: **predeclared stronger established-baseline sensitivity; not a novelty claim and not successor training**.

## Why this follow-up is needed

The frozen eight-complex CA-ProteinMPNN Dockground pilot did not trigger the preregistered baseline-collision gate: mean complex `Delta_pose = -0.218441`, bootstrap 95% interval `[-0.440068, -0.043551]`, and 2/8 complex means were positive. That result is retained unchanged. A post-run physical audit then found that every Dockground `G+` pose had at least one raw all-heavy contact below the 1.5 Angstrom gate imposed on `G-`. Because CA-ProteinMPNN sees only C-alpha coordinates, the run remains a useful CA-geometry pilot, but it is insufficient for a final physical-control or novelty decision.

This sensitivity asks whether the stronger **official full-backbone ProteinMPNN v_48_020**, which sees N/CA/C/O, already shows a robust positive correct-pose contribution under a model-input-symmetric backbone plausibility rule. It does not repair side chains and therefore still does not certify an all-atom physical control.

## Frozen source and model

- Dockground Set 2 archive SHA256: `aae9fcd72a6b27b907dca630d148e68622bceef1154326acdc1535bd4596087d`.
- Existing score-blind 20-complex queue SHA256: `054987188f5fa52f6df4f82a6b6530ee85c2d0c7999d5433f4562164a130f8f5`.
- Frozen Dockground HTML SHA256 retained for provenance: `739454b1b4ce61578b7bf699d459b8ea6ae8c3e43b72e6b102a41407fe63767b`.
- Official ProteinMPNN upstream commit: `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`.
- `protein_mpnn_utils.py` SHA256: `74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b`.
- `vanilla_model_weights/v_48_020.pt` SHA256: `c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd`.

## Score-blind cohort rule

Start from the already frozen 20-complex hash-ranked queue. For each row, retain the original Dockground wrong-pose gates unchanged, then additionally require **both** `G+` and selected `G-` to have minimum inter-chain distance `>= 1.5 Angstrom` when measured only over the N/CA/C/O backbone atoms actually visible to full ProteinMPNN. No model probability participates in this filtering.

A geometry-only screen performed before any full-cohort scoring gives the first eight passing queue entries as ranks **1, 2, 3, 4, 6, 8, 9, 10**: `4pj2`, `1wrd`, `1ycs`, `4gmj`, `4j4l`, `2a5d`, `3f1p`, `2gwf`. Rank 5 `1he1` fails the original wrong-pose gate; rank 7 `1jk9` is excluded by the new symmetric rule because its `G+` minimum N/CA/C/O distance is `0.556 Angstrom` while `G-` is `1.789 Angstrom`.

The curation command must run with `--curate-only` first and write the paired-pose manifest before the full ProteinMPNN model is constructed. A later scoring invocation must re-create the same cohort and match that frozen manifest before inference.

## Matched A/B/C intervention

For every `G+`-defined binder design position, score the same native residue under:

- `A`: strict binder-only full backbone and visible binder context, target absent;
- `B`: same binder plus the same target in Dockground model-1 `G+`;
- `C`: same binder plus the same target rigidly repositioned to the selected credible `G-`.

The runner replaces all queried binder native tokens by X in every arm and uses the reviewed visible-first/query-next/remaining-masked-last conditional order. Target identity, target conformer, binder backbone, binder labels/context and design mask are fixed between `B` and `C`; only relative target pose changes.

For residue `i`, retain `Delta+`, `Delta-`, and `Delta_pose = Delta+ - Delta-`. The primary complex-level statistic is mean `Delta_pose` over the fixed design positions.

## Predeclared collision rule

Use the same intentionally conservative collision warning as the CA pilot: 20,000 deterministic complex-bootstrap resamples with seed `20261004`. Treat the established-baseline capability as a collision signal only if both are true:

1. the 95% bootstrap lower bound for mean complex `Delta_pose` is greater than zero; and
2. at least 75% of complex-level mean `Delta_pose` values are positive.

Failure to meet this rule means only **no baseline collision established in this eight-complex sensitivity**. It does not prove ProteinMPNN lacks pose-specific information, and it does not establish successor novelty.

## Interpretation boundary

This sensitivity strengthens the baseline audit because the model receives the full protein backbone rather than C-alpha only. It still uses unrefined Dockground component poses and does not symmetrically relax all atoms. Therefore even a negative result cannot close the physical-control question. The successor claim remains provisional until the exact-mechanism audit, target-identity control, stronger/multiple baselines as needed, and genuinely physical matched-pose confirmation survive.

The original PR #5 validation and final holdout remain untouched and are not part of this sensitivity. No successor training expansion is permitted from this protocol alone.

## Implementation-only smoke test disclosure

Before freezing this protocol, the full-backbone runner was exercised on queue-rank 17 `4wm0` only to verify tensor semantics and numerical execution. Thirteen design positions produced finite outputs; its mean `Delta_pose` was approximately `-0.0632`. `4wm0` is not one of the first eight selected by the above rule, and that smoke value did not influence the cohort rule, thresholds, endpoint, or collision criterion.
