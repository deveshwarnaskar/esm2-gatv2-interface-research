# Successor claim boundary — 2026-10-04

Status: candidate research direction, not a novelty claim.

## Not novel and not claimable

The successor must not claim novelty for any of the following by themselves:

- ESM-2 or another protein language model plus supplied 3-D structure;
- GAT/GATv2, graph attention, geometric cross-attention, or an equivariant encoder;
- fixed-backbone or complex inverse folding;
- target-conditioned binder sequence design in broad form;
- residue-level attention or compatibility scores;
- native-versus-decoy docking classification or pose ranking;
- a scalar trust/confidence/utility gate;
- masked native-residue reconstruction;
- RFdiffusion or another upstream backbone generator.

These capabilities overlap established work including PST, ProteinMPNN, LM-Design, SurfDesign, EvoStruct, RLA, Refold, DOVE/GNN-DOVE, DFMDock, AlphaFold-family confidence metrics and related systems.

## Candidate scientific contribution

The candidate contribution is narrower:

> Explicitly decompose binder-intrinsic sequence constraints from the residue-level marginal sequence-design contribution of a specific target interface, then learn that target-interface residual from matched physical interventions in which the target, binder backbone, binder sequence context and design mask are held fixed while only the relative target-binder pose changes.

For binder residue i:

- `P0_i(a) = P(a_i=a | binder backbone, fixed binder context)`
- `PG_i(a) = P(a_i=a | binder backbone, fixed binder context, target identity/structure, pose G)`
- `U_i(G) = log PG_i(y_i) - log P0_i(y_i)` for the native training residue `y_i`.

Matched counterfactual training should prefer `U_i(G+) > U_i(G-)` at interface positions, where `G+` is native/near-native and `G-` is a physically credible wrong pose.

The architecture must make the decomposition identifiable: the binder-only path never receives target information, and the target path is constrained to act as a correction rather than silently relearning the binder-only task.

## Novelty gate

No publication/CV claim may call the architecture novel until both conditions hold:

1. final exact-mechanism collision review does not find an equivalent published method; and
2. strong existing complex inverse-folding baselines fail to reproduce the same controlled residue-level target-interface effect under matched inputs.

A negative answer is acceptable and must be preserved. The original final holdout stays sealed until the mechanism and evaluation protocol are frozen.

## Current ProteinMPNN warning

A two-family descriptive CA-ProteinMPNN pilot on the active PR #6 branch already shows that supplying the full complex can improve native-sequence likelihood relative to binder-only scoring on those two examples (family-macro complex-minus-binder mean about -0.57 NLL; this is tiny-sample descriptive evidence only). Therefore the successor must not claim novelty for "target context improves sequence design." The unresolved question is narrower: whether the correct relative target pose contributes a reproducible residue-level sequence effect beyond binder-only prediction and beyond what standard complex inverse folders already produce under matched wrong-pose interventions.
