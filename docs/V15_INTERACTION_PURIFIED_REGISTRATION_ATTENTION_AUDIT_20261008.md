# V15 interaction-purified registration attention — architecture audit — 2026-10-08

**Status: PLAUSIBLE_COMPOSITION_CANDIDATE. Novelty claim: NONE. No protected validation/final holdout access. V12-V14 negative outcomes remain binding.**

## Why V15

V12-V14 all tried to make the *content* of the target-conditioned correction itself equal to a purified registration interaction. That created strong nulls, but the development screens repeatedly showed almost no useful registration sensitivity. The ordinary GATv2 comparator retained a small positive registration signal while the heavily purified residual/logit paths were nearly inert.

V15 changes where the constraint lives. It does **not** force the target-conditioned message/value to be pure interaction. Instead, the ordinary target/geometry value path is preserved, and only the **attention routing scores** are purified so that target-feature x geometry registration controls *which incoming target messages are emphasized*.

## Architecture

For one receiving binder residue i, let the incoming target features be 	_j, the fixed geometry-slot features be g_k, and the binder query be h_i.

A shared GATv2-style compatibility scorer forms a complete local pair matrix

S_i[j,k] = w_s^T LeakyReLU(W_q h_i + W_t t_j + W_g g_k).

For the V15 arm, remove target-only and geometry-only score components by exact two-axis centering:

C_i = H_t S_i H_g,

or entrywise

C_i[j,k] = S_i[j,k] - mean_k S_i[j,k] - mean_j S_i[j,k] + mean_{j,k} S_i[j,k].

Only the observed registration diagonal is used for routing:

lpha_j = softmax_j(C_i[j,j]).

The value path remains ordinary and unpurified:

_j = W_v t_j + W_ev g_j,

m_i = sum_j alpha_j v_j,

h_i' = h_i + tanh(gamma) W_o m_i.

The closest attribution baseline uses exactly the same parameters and value path but routes with the raw observed GATv2 compatibility scores:

lpha_j^raw = softmax_j(S_i[j,j]).

Thus V15 can be compared against a **parameter-identical raw-attention arm**.

## Exact behavior

1. If the compatibility matrix is additive, S[j,k]=c+f(t_j)+q(g_k), then C=0 and V15 attention becomes uniform.
2. Unlike V12/V14, this does **not** zero the target-conditioned message: the ordinary values still flow under uniform attention.
3. A genuine target-feature x geometry compatibility interaction can make the centered diagonal nonuniform and change routing.
4. One-edge neighborhoods still pass their ordinary value exactly; they are not structurally dead.
5. Jointly reordering the observed target/geometry edge list leaves the result unchanged.
6. The scalar gate starts at zero, so the frozen ESM-2 baseline is recovered exactly at initialization.
7. Complexity is O(M^2) per receiving neighborhood.

This is a stricter routing inductive bias, not a larger universal function class. A sufficiently flexible ordinary network could represent the same final mapping.

## Why this is materially different from V12-V14

- V12 subtracted a permutation-mean **hidden residual**, so additive/marginal target context vanished from the target branch.
- V13 moved to an exact full-permutation likelihood ratio but encountered a permanent partition function.
- V14 purified a candidate-AA/target/geometry **logit tensor** and its defining branch remained nearly insensitive in the frozen screens.
- V15 preserves the ordinary value/content channel and restricts only the routing competition among incoming target messages.

The motivation is empirical and mechanistic: keep useful target/geometry content available while asking registration-sensitive interaction to decide *where attention goes*.

## Prior-art boundary

The following are explicitly **not** novelty claims:

- GAT/GATv2 attention;
- attention score centering or double centering;
- ANOVA/main-effect removal;
- target-aware inverse folding;
- geometry-conditioned amino-acid or residue interactions;
- contrastive/counterfactual controls;
- zero-start adapters.

A particularly important generic collision is the published neural-network disclosure US20240362420A1, which applies double-centering operations inside an attention construction. Therefore **double-centered attention itself is not new**. General protein-design methods such as ProteinMPNN/LigandMPNN, CARBonAra, LM-Design and related geometric transformers also occupy broad structure-conditioned attention/message-passing design.

The only composition-level hypothesis retained for testing is narrower: **within a target-to-binder sequence-design adapter, construct the complete local target-feature x geometry compatibility matrix, remove both marginal score components, use only the observed registration diagonal of that purified matrix to normalize attention, while retaining an ordinary unpurified value path and a parameter-identical raw-attention control.**

A bounded search has not yet located an inspected protein-sequence-design model implementing that exact internal rule. This is not proof of worldwide priority.

## Fast falsification gate

Before any domain fit, verify synthetically that:

- additive score matrices produce uniform V15 attention;
- unpurified values still pass under that null;
- a true interaction changes routing;
- raw and centered modes have identical parameter sets;
- one-edge neighborhoods are not dead;
- joint edge reordering is invariant;
- zero-start recovers the base state exactly;
- the centered mode is not numerically identical to the raw mode on an interaction witness.

Only if these pass should production code and one tiny train-derived smoke be run. The original validation and final holdout remain sealed.
