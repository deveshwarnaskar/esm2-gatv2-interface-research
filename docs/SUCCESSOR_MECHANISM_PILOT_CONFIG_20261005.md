# Successor mechanism pilot implementation freeze — 2026-10-05

Status: **frozen before the first development score**. This document translates the already-frozen successor mechanism into one bounded implementation. It is not a novelty claim.

The canonical machine-readable configuration is `configs/successor_mechanism_pilot_v0_20261005.json`. The train/development split is already frozen at SHA256 `af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8`.

## Binder-only foundation

Use the pinned official full-backbone ProteinMPNN v_48_020 checkpoint as a **frozen binder-only distribution**. The target is excluded when P0 is computed. The same frozen G+ design mask is used for every intervention. Conditional scoring follows the already-reviewed visible-first/query-next/remaining-design-masked-last semantics.

The 20-way binder-only log probabilities are also the detached binder representation supplied to the residual branch. This avoids inventing a new generic inverse-folding encoder or depending on undocumented ProteinMPNN internals.

## Target and geometry representation

Target residue identity is a canonical 20-way one-hot vector. No ESM-2 or other PLM is used in this bounded pilot; adding one would introduce unnecessary capacity and another collision surface before the mechanism itself is established.

The cross-interface graph uses the repository's reviewed invariant C-alpha graph: target residue -> frozen binder design position edges within 8 Å, with 16 Gaussian RBF distance features. `G+` and `G-` use the same target identity, binder backbone, binder sequence context and design positions; only the frozen relative target pose changes.

The target-identity null keeps G+ coordinates fixed and applies the deterministic within-target sequence permutation frozen in `DOCKGROUND_SUCCESSOR_MECHANISM_SPLIT_20261005.md`.

## Residual architecture

- binder dimension: 20;
- target dimension: 20;
- edge dimension: 16;
- hidden dimension: 64;
- detach base: true;
- per-amino-acid residual centering: true;
- message-zero subtraction: true.

The last item means the correction is `Head(binder,message) - Head(binder,0)`, so binder context may modulate a target message but cannot create a target-branch correction by itself.

## Frozen arms and objectives

Both learned arms share the same initialization seed, architecture, optimizer and data order. They differ only in the counterfactual-loss coefficient.

- `no_cf`: beta = 0;
- `counterfactual`: beta = 1.

For both arms:

- native conditioned cross-entropy weight = 1.0;
- target-identity-null ranking weight = 0.5;
- target-identity margin = 0.1;
- pose counterfactual margin = 0.2;
- base loss weight = 0 because ProteinMPNN is frozen;
- non-interface loss weight = 0 because V0 receiver nodes are the predeclared G+ interface design positions; no-cross-edge positions are exact zero by construction and tested separately.

Target-identity loss is `relu(0.1 - U_native(G+) + U_permuted(G+))`, averaged over frozen design residues. Pose counterfactual loss is the already-defined `relu(0.2 - U(G+) + U(G-))`.

## Optimization budget

Use seeds 7, 17 and 27. For every arm/seed train exactly 100 epochs over the 20 train complexes, one complex per optimizer step, with a deterministic seeded permutation each epoch. Use AdamW, learning rate 1e-3, weight decay 1e-4, gradient clip norm 1.0 and no scheduler.

There is **no development checkpoint selection**. Development is evaluated once, after the final epoch, for each arm/seed. Training metrics may be logged during optimization but cannot change epochs, width, learning rate, margins, loss weights or architecture.

## Pre-run compute eligibility

Before constructing ProteinMPNN, reconstruct every frozen train/development complex from the pinned Dockground source bytes and require all frozen binder design positions to have complete N/CA/C/O backbone atoms. Target and wrong-pose target residues must retain valid C-alpha coordinates for the residual graph. Reconstructed design positions, source hashes, and frozen wrong-pose index must match the split manifest.

This is a score-blind compute-compatibility gate. If any frozen split member fails it, stop this V0 run and preserve the failure; do not backfill, move components, weaken the atom requirement, or switch the base model after seeing any model output.

## Evaluation and stopping

Residue effects are averaged within complex, then complexes are averaged within the frozen family component, then components receive equal weight. The deterministic component bootstrap uses 20,000 draws with seed 20261005.

The continue/stop rule remains exactly the one frozen in `DOCKGROUND_SUCCESSOR_MECHANISM_SPLIT_20261005.md`. A failure is preserved and stops scale-up. A pass only authorizes a later independent confirmation using a different pose/decoy source.

The original PR #5 validation and final holdout remain unscored for successor selection. PR #5/#6 negative evidence remains preserved.
