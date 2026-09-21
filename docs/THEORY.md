> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Theory, connected to the code

## 1. What is being predicted?

A token is an integer identifier for an amino acid or a special marker. A hidden
state is a vector, not a probability. An LM head maps a hidden state to logits;
softmax converts these scores into a categorical distribution.

Let S_T be target sequence, S_B binder sequence, X_T/X_B their aligned coordinates,
and M the set of masked binder positions. The model estimates conditionals

`p_theta(a_i | S_B with M masked, S_T, X_T, X_B)`, for i in M.

It does not directly estimate binding affinity, a folding structure or a
normalized joint probability over the entire binder. Simultaneous masked
conditionals do not automatically form an autoregressive sequence model.
See [ESM-2](https://doi.org/10.1126/science.ade2574) and its
[forward pass](https://github.com/facebookresearch/esm/blob/main/esm/model/esm2.py).

## 2. Where the new computation enters

Encode target and masked binder separately through k Transformer layers:

`t_j = stop_gradient(ESM_1:k(S_T)_j)`

`h_i = ESM_1:k(mask(S_B,M))_i`.

The same backbone weights are used, but target representations cannot read the
binder. In `model.py`, the upstream layer returns `[tokens,batch,width]`.
The hook replaces binder residue rows after layer k and leaves boundary rows
unchanged at that point. Upstream ESM then executes layers k+1 through L, final
normalization and its tied LM head. Thus:

`logits = LM_head(LayerNorm(ESM_(k+1):L(h_tilde)))`.

That causal computational path is the difference from feeding final ESM embeddings
to a downstream classifier. It does not prove that the changes are useful.

## 3. Invariant interface graph

An edge `(j,i)` means target residue j sends a message to binder residue i.
`d_ij = ||X_T[j] - X_B[i]||_2`; include it if `d_ij <= r`.
For centers mu_l and width s, `e_ij[l] = exp(-((d_ij-mu_l)/s)^2)`.
RBFs turn one distance into a smooth vector of proximity measurements; the model
can learn responses to different distance ranges. Distance features are established
practice, including [ProteinMPNN](https://github.com/dauparas/ProteinMPNN).

For an orthogonal R and common translation c,
`||(X_T[j]R+c)-(X_B[i]R+c)|| = ||(X_T[j]-X_B[i])R|| = d_ij`.
Consequently adjacency and RBFs are invariant, and so are predictions if sequence
inputs stay fixed. Floating-point differences near the cutoff can change edges;
the test uses coordinates away from this boundary. A rigid transformation of
only one chain is a different physical interface and should change the inputs.
Distances are also reflection-invariant; adding chirality requires richer features.

## 4. GATv2 message and residual gate

For each incoming edge form `u_ij = W_q h_i + W_k t_j + W_e e_ij`.
Our single-head scores and values are:

`s_ij = a^T LeakyReLU(u_ij)`

`alpha_ij = exp(s_ij) / sum_{j' in N_T(i)} exp(s_ij')`

`m_i = sum_j alpha_ij (W_v t_j + W_ev e_ij)`

`h_tilde_i = h_i + tanh(g) W_o m_i`.

Dimensions: h/t are D, e is R, u/value/m are H, W_o maps H to D, and g is scalar.
Only binder states are updated. Empty neighborhoods have `m_i=0` with no output
bias, so they get an exact identity update. Edge features enter values as well as
scores: a node with one neighbor has alpha=1, so score-only distances would have
no effect. This extension is explicitly shared across matched attention ablations.

GAT instead uses `s_ij = LeakyReLU(a^T u_ij)`. Moving the nonlinearity before the
scalar projection enables query-dependent ranking in GATv2. The static-ranking
statement applies for a common set of keys with fixed pairwise features; differing
edge geometry can itself change rankings, so our tests hold edge features fixed
when isolating the attention mechanism. Original theory:
[Brody et al.](https://arxiv.org/abs/2105.14491),
[authors' code](https://github.com/tech-srl/how_attentive_are_gats).

At g=0, tanh(g)=0 exactly. The entire ESM forward therefore matches the base
model for identical inputs and evaluation mode. Initialize W_o normally: at
g=0 the gate derivative is generally nonzero, while message-weight derivatives
are initially zero. If both gate and W_o start at zero, neither branch receives
the useful first-step signal. Tests check that the gate moves and message weights
then receive gradients.

Frozen weights mean `requires_grad=False`, not “disable differentiation everywhere.”
Later frozen Transformer layers must still differentiate their outputs with
respect to the updated hidden states. Only target encoding uses `no_grad`.

## 5. Objective and proposed extensions

`L_MLM = -(1/|M|) sum_{i in M} log p_theta(S_B[i] | masked inputs, geometry)`.
Compute only at masked binder residue positions; exclude special tokens. The
backbone receives no original label at a masked position. Do not derive hidden
features or binder side-chain features from the held-out answer.

The initial implementation uses only L_MLM. A later geometry preference objective
could compare matched sequence scores under native and decoy geometries:
`max(0, margin - score(native) + score(decoy))`. This is an experimental ranking
loss, not a thermodynamic identity or proof of binding. Trivial far-away decoys
test graph access, but do not establish molecular recognition. Hard decoys should
control interface size, distance statistics, clash rate and target identity.
Global common rotations are invariance controls, never negative examples.

## 6. Comparator interpretation

[PST](https://github.com/BorgwardtLab/PST) injects structural representations into
attention projections. Our `PSTLikeStructuralComparator` uses an intra-binder
mean-message residual between layers; it is deliberately labelled a reduced
structural ablation, not PST. It tests whether any binder geometry helps. A full
PST implementation and richer inverse-folding baselines remain necessary before
claiming superiority over published approaches.

Attention weights are model coefficients, not experimentally verified contacts
or causal interaction energies. Changes in logits establish computational
dependence; better held-out metrics establish statistical utility; binding assays
would be needed to establish biological utility.
