# Successor architecture specification V0 — Counterfactual Target-Interface Residual Designer

Status: implementation candidate for the novelty-first kill test. Internal working name only.

## Practical task

Input:

- target amino-acid sequence `T`;
- target 3-D structure `X_T`;
- candidate binder backbone `X_B`;
- optional fixed binder residues/context `S_B_fixed`;
- binder design-position mask `M`;
- one relative target-binder pose `G` at inference.

Output:

- a 20-amino-acid probability distribution for every designable binder residue;
- the binder-only distribution for the same residues;
- a target-interface logit residual for each residue and amino acid;
- diagnostic residue-level realized target-interface contribution.

The system is an inverse-folding/sequence-design model. It does not generate a backbone and is not a folding or docking classifier.

## Architecture

### 1. Binder-only foundation

Use an established inverse-folding representation rather than rebuilding generic backbone sequence design.

For binder residue `i`:

`b_i = BaseEncoder(X_B, S_B_fixed)_i`

`z0_i = BaseHead(b_i)`

`P0_i = softmax(z0_i)`

The base path MUST NOT see target sequence, target coordinates, cross-chain contacts, or pose labels. In the first implementation, the base encoder can be a compact ProteinMPNN-style module or a frozen/adapter-wrapped established inverse-folding encoder. The scientific contribution is not this foundation.

### 2. Target representation

Encode target identity separately:

`hT_j = TargetEncoder(T, X_T)_j`

A frozen small PLM representation may be combined with target backbone-frame features. The target encoder is not claimed as novel.

### 3. Geometry-conditioned cross-interface residual

For each target residue `j` near binder residue `i`, construct edge features `e_ij(G)` from the supplied pose. The first implementation may consume the repository's validated invariant edge tensors; a richer all-atom/local-frame representation can replace them later without changing the scientific claim.

Use a geometry-conditioned cross-interface operator:

`m_i(G) = CrossGeom(b_i, {(hT_j, e_ij(G)) : j in N_T(i)})`

The operator may be geometric attention or equivariant message passing. It is infrastructure, not novelty.

### 4. Explicit amino-acid logit residual

Do not inject an unrestricted hidden-state message into the base model as old CIGAT did. The target branch produces an explicit amino-acid correction:

`delta_z_i(G) = ResidualHead(m_i(G), b_i)`

For the bounded V0 implementation, compute this as a message-induced difference,
`ResidualHead(m_i(G), b_i) - ResidualHead(0, b_i)`. This keeps binder context as
a modulator while preventing the residual branch from becoming a second generic
binder-only inverse folder when the interface message is zero.

Center each correction across amino acids:

`delta_z_i <- delta_z_i - mean_a(delta_z_i[a])`

This prevents the target branch from winning by adding a meaningless global logit offset and makes the correction directly interpretable as a redistribution of amino-acid preference.

Target-conditioned logits are:

`zG_i = stopgrad_or_fixed_base(z0_i) + delta_z_i(G)`

and

`PG_i = softmax(zG_i)`.

For V0, stop-gradient applies to both `z0_i` and the binder-only representation
`b_i` when they are consumed by target-conditioned losses. If the base is
learnable, `L_base` is the path allowed to update it. Joint base/residual
back-propagation is an explicitly named ablation, not the default mechanism.

V0 deliberately has no mandatory sigmoid trust gate. A gate is an ablation/engineering option because generic utility gating already exists in prior work. The core mechanism is the identifiable binder-only distribution plus a counterfactually supervised target-interface residual.

### 5. Null-intervention constraints

The interface residual should collapse toward zero when target information should not matter.

Required nulls:

- no cross-interface edges -> exact zero residual;
- non-interface binder positions -> conditioned distribution should stay close to binder-only;
- target identity shuffle/ablation at fixed geometry -> target-specific chemical contribution should weaken rather than remain unchanged;
- binder-only prediction must be invariant to all target interventions by construction.

These constraints prevent the residual branch from becoming a second generic inverse folder.

## Counterfactual training

For the same target/binder pair and the same design mask, provide:

- `G+`: native or accepted near-native pose;
- `G-`: physically credible wrong pose.

Everything except the relative pose is held fixed.

### Base loss

`L_base = -sum_i log P0_i(y_i)`

### Native conditioned loss

`L_native = -sum_i log PG+_i(y_i)`

### Realized marginal target-interface contribution

`U_i(G) = log PG_i(y_i) - log P0_i(y_i)`

### Counterfactual contribution ranking

For interface residues `I`:

`L_CF = sum_{i in I} max(0, margin - U_i(G+) + U_i(G-))`

This is the primary mechanistic objective. It does not ask only whether the native pose has a higher scalar docking score. It asks whether the correct target pose contributes more useful residue-specific sequence information than a plausible wrong pose.

### Non-interface invariance

`L_nonint = sum_{i not in I} KL(PG+_i || P0_i)`

### Target-identity intervention

For a target-identity-shuffled condition `G+, T_shuffle`, penalize target-specific residual magnitude or utility when chemistry is destroyed while geometry is preserved. This is a second intervention axis and helps distinguish chemical target use from anonymous contact geometry.

### Total V0 objective

`L = L_native + alpha*L_base + beta*L_CF + gamma*L_nonint + eta*L_target_shuffle`

All weights and margins must be frozen from train/development data before independent confirmation.

## Inference

Inference needs only one candidate target-binder pose.

1. compute binder-only `P0`;
2. compute target-interface residual `delta_z(G)`;
3. form `PG = softmax(z0 + delta_z)`;
4. sample/select amino acids at designable positions;
5. report diagnostic `delta_z` and optional realized/estimated interface contribution.

Wrong poses are a training and evaluation intervention, not a required inference input.

## Why this is not CIGAT v2

Old CIGAT:

- frozen ESM-2 hidden states;
- target-to-binder GATv2 structural message;
- hidden-state residual gate;
- masked native-residue NLL;
- no explicit binder-only versus target-conditioned distribution decomposition;
- no paired pose intervention as the central objective.

This candidate:

- starts from a dedicated binder-only inverse-folding distribution;
- target information is a separate explicit logit correction;
- the correction is identifiable and zero under null interventions;
- the same complex is evaluated under matched `G+` and `G-` poses;
- training directly optimizes the difference in residue-level marginal sequence contribution;
- target identity shuffle adds a second causal/interventional control;
- the method is judged on whether the interface residual generalizes across families and decoy sources, not only on native reconstruction NLL.

## Required ablations

At minimum compare:

1. binder-only base;
2. full-complex ProteinMPNN or equivalent established inverse folder;
3. residual architecture without `L_CF`;
4. residual architecture with `L_CF`;
5. no target identity (geometry only);
6. native target identity with shuffled/ablated geometry;
7. optional utility gate versus no gate;
8. old CIGAT/factorized pose baseline;
9. pose-quality-only baselines (RLA/docking score where feasible).

The architecture survives only if the counterfactual objective improves the paired target-interface contribution endpoint on prospectively separated families and does not reduce to ordinary docking-quality prediction.
