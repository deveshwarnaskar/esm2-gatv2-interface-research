# V18 odd swap-set residual — architecture audit — 2026-10-09

**Status: PLAUSIBLE_COMPOSITION_CANDIDATE. Novelty claim: NONE. No biological fit performed. Original validation/final holdout and V8 confirmation remain SEALED. V12-V17 negatives/rejections remain binding.**

## Why V18

V17 was rejected before fitting because its linear mean over all pairwise swap contrasts has an exact closed form: it is only a neighbourhood-size-dependent rescaling of observed-diagonal minus all-pairs mean, i.e. the same centered-registration statistic family already explored by V12.

V18 keeps the useful local mixed-difference object but forbids a linear all-pairs collapse. For each receiving binder residue, construct the same shared pair tensor `U[j,k]` over incoming target feature `j` and fixed geometry slot `k`, then form

`D[j,k] = U[j,j] + U[k,k] - U[j,k] - U[k,j]` for every `j < k`.

Instead of averaging `D` directly, apply a shared **bias-free odd nonlinear map** to each pair token before permutation-invariant pooling:

`z[j,k] = tanh(W D[j,k])`

`d_swap = mean_{j<k} z[j,k]`.

A separate zero-start projection/gate can inject `d_swap` alongside the intact ordinary GATv2 target path. The scientific interpretation is a set of counterfactual pair-of-contact interaction tokens rather than one collapsed neighbourhood statistic.

## Exact properties

1. Additively separable target-only plus geometry-only pair representations give `D=0`, therefore V18 is exactly zero on that null.
2. For a two-edge neighbourhood, swapping the two target features flips `D` and therefore flips the odd nonlinear token exactly.
3. One-edge neighbourhoods have no swap token; the swap path is zero while the ordinary base path can remain active.
4. Shared token encoding plus mean pooling is invariant to joint relabeling of incoming edges.
5. Complexity is `O(M^2 HZ)` for local degree `M`, contrast width `H`, encoded width `Z`; no factorial orbit or permanent appears.
6. Because the nonlinearity is applied **before** pooling, V18 is not determined by the V17/V12 diagonal-minus-grand-mean statistic.

## Anti-collapse witness

`scripts/research_audit/verify_v18_odd_swap_set.py` constructs two `3 x 3 x H` pair tensors whose V17 linear summary is identical to floating-point precision while their V18 odd-set outputs differ substantially.

Frozen seed 1818 results:

- same V17 linear-summary error: `4.440892098500626e-16`;
- V18 output difference: `1.1844463580018492`;
- additive-null output norm: `3.1226827722227517e-16`;
- two-edge swap sign-flip error: `1.3877787807814457e-16`;
- genuine interaction output norm: `0.5625094610361747`;
- nonlinear-vs-linear scaling gap: `0.4207171192308719`.

All frozen algebraic assertions pass.

## Prior-art boundary

The following ingredients are explicitly **not** novelty claims:

- mixed finite differences / quadrilateral interaction operators;
- DeepSets / shared nonlinear set encoders;
- odd activations and sign-equivariant maps;
- hypergraph / higher-order message passing;
- GATv2, residual branches and zero-start gates;
- target-conditioned inverse folding and geometry-aware sequence design.

Recent protein inverse-folding work already includes geometric attention, dense pair encoders, recurrent interaction modules, higher-order structural reasoning, and target/ligand-conditioned sequence design. Generic interaction-decomposition work also directly studies second-order mixed differences. Those broad territories are occupied.

A bounded search on 2026-10-09 did **not** locate an inspected protein sequence-design architecture that simultaneously: (i) forms within-interface target-feature/geometry counterfactual pair swaps, (ii) represents each observed-vs-swapped difference as a vector token, (iii) applies a shared odd nonlinear encoder to each token before pooling, and (iv) injects the resulting counterfactual set residual while preserving an ordinary target-message fallback path.

This is only a narrow composition hypothesis, not proof of worldwide historical priority.

## Fast decision rule

Do not train yet if an exact equivalence or close protein-design collision is found. Otherwise implement the production block and matched control, then run one small predeclared train-derived smoke. The protected validation and final holdout stay sealed.

The architecture should be rejected immediately if the production computation reduces to a symmetric linear statistic of the pair tensor, if the odd sign property is lost, or if a close existing protein-design method is found to perform the same internal counterfactual pair-token computation.
