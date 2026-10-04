# Candidate Successor Architecture Specification V1

**Status:** candidate mechanism specification; **not a novelty claim**.  
**Working label:** *Counterfactual Interface Contribution Designer* (descriptive only).  
**Research branch:** `research/novelty-first-successor-concept-20261004`.

This specification freezes the technical meaning of the candidate successor so later code cannot quietly drift into another generic CIGAT/PST-style structural adapter.

## 1. Practical task

For each target-conditioned binder design problem, the model receives:

- target amino-acid sequence `T`;
- target 3-D structure/backbone `X_T`;
- candidate binder backbone `X_B`;
- optional fixed binder residues / visible binder context `S_B^fixed`;
- design mask `M`;
- relative target-binder pose `G`.

For every designable binder residue `i`, it returns:

1. a binder-only amino-acid distribution `p_i^0(a)`;
2. a target/interface-conditioned amino-acid distribution `p_i^G(a)`;
3. a diagnostic estimate of the incremental target-interface contribution at residue `i`;
4. candidate binder sequences sampled/decoded from the conditioned distributions.

The model does **not** generate the binder backbone. RFdiffusion or another generator may supply `X_B` upstream later.

## 2. Identifiable architectural decomposition

### 2.1 Binder-only foundation

A strong established inverse-folding encoder is reused rather than reinvented. ProteinMPNN-style structural representations are the default Week-1 foundation.

The binder-only path never receives target identity or target coordinates.

For residue `i`:

`z_i^0 = f_base(X_B, S_B^fixed, M)_i`

`p_i^0 = softmax(z_i^0)`

This path represents what can be inferred from the binder's own fold and visible sequence context.

### 2.2 Target representation

Target residues receive semantic/sequence representations:

`h_j^T = PLM(T)_j`

ESM-2 may be used initially because the repository already supports it, but the PLM is a reusable component, not the claimed contribution.

### 2.3 Explicit cross-interface geometry

For binder residue `i` and neighboring target residue `j`, construct edge features `e_ij(G)` from physically meaningful relative geometry.

Candidate features include:

- RBF encoding of C-alpha distance;
- minimum heavy-atom distance when complete atoms are available;
- target translation in the binder residue local backbone frame;
- relative N-CA-C backbone-frame orientation;
- contact/interface indicators;
- optional atom-contact categories.

These features are engineering choices, not novelty claims.

### 2.4 Cross-interface interaction operator

Compute a target-conditioned message:

`m_i(G) = CrossGeom(h_i^B, {h_j^T, e_ij(G)}_{j in N_T(i)})`

`CrossGeom` may be geometric cross-attention, an equivariant message-passing block, or another well-tested operator. GATv2 is allowed but is no longer architecturally privileged.

Convert this message into an amino-acid-logit correction:

`Delta z_i(G) = W_delta m_i(G)`

### 2.5 Explicit target-interface contribution path

The target-conditioned logits are:

`z_i^G = z_i^0 + u_i(G) * Delta z_i(G)`

`p_i^G = softmax(z_i^G)`

`u_i(G)` is a residue/pose-dependent contribution coefficient estimated from binder state, interface message and local geometric quality features.

The gate itself is **not** a novelty claim. Generic structural utility/confidence gating already exists. Its role is to make the target-specific correction inspectable and ablatable.

## 3. Counterfactual quantity

For native training residue `y_i`, define the realized target-interface sequence contribution:

`U_i(G) = log p_i^G(y_i) - log p_i^0(y_i)`

Training uses matched pose interventions for the **same target and same binder**:

- `G+`: native/near-native pose;
- `G-`: physically plausible wrong pose.

The target sequence, binder backbone, binder sequence labels and design mask are held fixed.

Desired relation at interface residues:

`U_i(G+) > U_i(G-)`

This is deliberately different from a generic docking classifier. The target quantity is the change in residue-level sequence-design evidence caused by the pose relative to an explicit binder-only reference.

## 4. Training objective

### Binder-only objective

`L_base = -sum_i log p_i^0(y_i)`

### Native target-conditioned objective

`L_native = -sum_i log p_i^{G+}(y_i)`

### Counterfactual interface contribution objective

For interface set `I` and margin `m`:

`L_CF = sum_{i in I} max(0, m - U_i(G+) + U_i(G-))`

### Non-interface invariance objective

For non-interface residues:

`L_nonint = sum_{i not in I} KL[p_i^{G+} || p_i^0]`

### Total

`L = L_native + alpha * L_base + beta * L_CF + gamma * L_nonint`

Hyperparameters are selected only from train-derived development data.

## 5. Inference

Inference requires one candidate target/binder pose, not a paired decoy.

For each designable residue:

1. compute binder-only logits `z_i^0`;
2. compute target/interface correction `Delta z_i(G)`;
3. estimate contribution coefficient `u_i(G)`;
4. form `z_i^G`;
5. decode/sample the binder sequence.

The model may additionally report `u_i(G)` and `p_i^G - p_i^0` as diagnostics. These diagnostics are not binding-affinity predictions.

## 6. Required ablations

The candidate mechanism is not considered supported unless the following are run on identical data/masks:

- binder-only foundation;
- full-complex ProteinMPNN or equivalent existing inverse folder;
- candidate without counterfactual loss;
- candidate without contribution coefficient (`u_i = 1`);
- candidate with target identity shuffled/ablated;
- candidate with native pose replaced by matched wrong pose;
- old CIGAT baseline;
- PST historical structure-aware PLM control;
- pose-quality controls where feasible (RLA / docking score / DockQ strata).

## 7. Primary mechanistic endpoint

For complex `k` with interface residues `I_k`:

`D_k = mean_{i in I_k}[U_i(G_k+) - U_i(G_k-)]`

The primary null is that the family-level distribution of `D_k` is not positive.

Report paired family-level bootstrap confidence intervals, effect sizes and family harm. Native masked-residue NLL remains secondary and is not binding evidence.

## 8. Data requirements

A usable counterfactual pair must preserve:

- same target identity;
- same binder identity/backbone;
- same design mask;
- same sequence labels;
- only relative target-binder pose changes.

Wrong poses must be physically plausible, maintain a real interface, avoid catastrophic all-heavy-atom clashes, and be stratified with standard pose-quality criteria (e.g. DockQ/CAPRI) independent of the new model score.

Training and confirmation cohorts require target-chain and binder-chain similarity control, domain checks, PINDER family/alias checks, and an explicit structural/interface-homology sensitivity analysis.

The historical sealed holdout remains untouched until architecture and evaluation protocol are frozen.

## 9. What makes this candidate different from old CIGAT

Old CIGAT asked:

> Can a structural message attached to frozen ESM-2 reduce masked native-residue NLL?

This candidate asks:

> What extra residue-level sequence-design evidence does this particular target interface contribute beyond binder-only inverse folding, and does that contribution specifically collapse or reverse under a matched physically plausible pose intervention?

The candidate contribution, if it survives prior art and experiments, is the **explicit decomposition and counterfactual learning of target-interface sequence contribution**, not the PLM, graph operator, geometric features, gate, docking engine or inverse-folding backbone.

## 10. Go/no-go

Do not scale this architecture unless both are true:

1. the exact mechanism survives a final full-text prior-art collision audit; and
2. strong existing inverse-folding baselines fail to robustly exhibit the same controlled target-pose marginal effect.

If either fails, preserve the interventional benchmark and search for a different gap rather than cosmetically changing layers.
