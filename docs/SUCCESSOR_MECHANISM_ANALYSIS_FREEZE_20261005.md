# Successor mechanism analysis freeze — 2026-10-05

Status: **frozen before the first successor development score**. This document only resolves how the already-frozen three training seeds are combined. It does not alter the architecture, data, optimization budget, margins, losses, split, or claim boundary.

The training configuration remains `configs/successor_mechanism_pilot_v0_20261005.json` (SHA256 `2f9920be375675a1f00d5ac48928b19dc6dd1d58050c2b3a0e65e7e0799dae77`). The split remains SHA256 `af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8`. The frozen ProteinMPNN-P0/geometry cache is SHA256 `d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17`.

## Seed aggregation

No seed may be selected by development performance. For each arm, first compute each complex's residue-mean quantities separately for seeds 7, 17, and 27, then average those complex-level quantities across the three seeds. Only after that seed average are complexes averaged within their frozen family component. Family components receive equal weight in the primary statistics and bootstrap.

The frozen six-component continue/stop rule is then applied to these seed-averaged component effects. In addition, as a conservative replication guard, the counterfactual arm's equal-component mean `Delta_pose` must be positive **for each of seeds 7, 17, and 27 individually**. This prevents one favorable initialization from carrying the mechanism.

The counterfactual-versus-`beta=0` comparison uses the same seed aggregation on both arms. Target-identity utility is evaluated on the counterfactual arm after the same seed/component aggregation. The component bootstrap remains 20,000 deterministic draws with seed 20261005.

No architecture, threshold, margin, loss weight, epoch count, split, null definition, or aggregation rule may be changed after successor development outcomes are read. A failed gate is preserved and stops scale-up. A passed gate authorizes only a separately frozen, family-separated confirmation using a different decoy/pose source; it is not a novelty or binding-success claim.

The original PR #5 validation and final holdout remain unscored.
