# Week-1 matched-pose CA-ProteinMPNN pilot findings — 2026-10-04

The frozen GitHub Actions pilot scored eight externally sourced Dockground Set 2 complexes under three matched conditions: strict binder-only, the same binder with the same target in Dockground's near-native pose `G+`, and the same binder with the same target in a selected incorrect pose `G-`. The G+-defined binder design mask and native residue labels were identical across all three conditions.

## Registered endpoint

For each design residue, `Delta_pose = [log p(y|G+) - log p(y|binder)] - [log p(y|G-) - log p(y|binder)] = log p(y|G+) - log p(y|G-)`.

At the complex level, the eight mean `Delta_pose` values were approximately:

- `4pj2`: -0.124222
- `1wrd`: -0.131158
- `1ycs`: -0.197251
- `4gmj`: -0.093345
- `4j4l`: -0.443717
- `1jk9`: +0.097649
- `2a5d`: -0.875527
- `3f1p`: +0.020041

Across complexes, mean `Delta_pose = -0.218441`, median `-0.127690`, and 2/8 complexes were positive. The deterministic 20,000-draw complex bootstrap interval for the mean was `[-0.440068, -0.043551]`.

The predeclared asymmetric collision rule required the bootstrap lower bound to exceed zero and at least 75% of complexes to be positive. It was **not met**. Therefore the correct decision is:

**NO_BASELINE_COLLISION_ESTABLISHED_IN_PILOT.**

This is not the same as showing that CA-ProteinMPNN cannot use target pose. In this small pilot, the observed direction was actually opposite the desired endpoint on most complexes: the native residue was often assigned higher probability under the selected wrong pose than under the near-native pose.

## Interpretation boundary

This result removes one immediate failure mode for the candidate successor: this specific official CA-ProteinMPNN configuration did not already reproduce a robust positive correct-pose marginal sequence contribution on the frozen eight-complex pilot. It does **not** establish novelty, biological utility, affinity, selectivity, or experimental binder success.

A post-run physical audit also found that the raw Dockground near-native poses have severe side-chain heavy-atom overlaps while the selected G- poses were required to pass a 1.5 Å heavy-atom separation gate. CA-ProteinMPNN does not receive side-chain atoms, and the C-alpha separations remain non-overlapping, so the run remains informative as a CA-geometry pilot. Nevertheless, the asymmetry prevents this pilot from serving as the final physically matched control. See `PHYSICAL_CONTROL_AUDIT.md`.

The original PR #5 validation/final holdout remains untouched. Successor training remains closed pending a symmetric physical-control sensitivity and at least one stronger matched inverse-folding comparator.
