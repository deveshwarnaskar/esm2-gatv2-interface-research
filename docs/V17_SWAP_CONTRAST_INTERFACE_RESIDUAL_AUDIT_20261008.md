# V17 vector swap-contrast interface residual — architecture audit — 2026-10-08

**Status: PLAUSIBLE_COMPOSITION_CANDIDATE. Novelty claim: NONE. No biological fit performed. Original validation/final holdout and V8 confirmation remain SEALED. V12-V16 results/rejections remain binding.**

## Why V17

V16 was engineered to retain the ordinary GATv2 path and use registration interaction evidence only as a separately gated scalar gain. A full-method audit then found a close protein-design precedent in ConTact's learned-gate x contact-confidence x antigen-message injection. That made V16 too close to an established confidence-gated sequence-design residual to serve as a strong headline architecture claim.

V17 therefore removes the scalar-confidence idea. The registration counterfactual itself becomes a **vector-valued residual computation**. The ordinary GATv2 target path remains intact, but a second path carries the discrete mixed difference between the observed feature-to-geometry assignment and pairwise-swapped assignments.

## Ordinary base path

For receiving binder residue `i`, incoming target features `t_j` and geometry slots `g_j`, keep the existing GATv2 path unchanged:

`p_j = W_q h_i + W_t t_j + W_g g_j`,

`s_j = w_s^T LeakyReLU(p_j)`,

`alpha_j = softmax_j(s_j)`,

`v_j = W_v t_j + W_ev g_j`,

`delta_base = W_o sum_j alpha_j v_j`.

## Vector swap-contrast path

Use the same query/key/geometry projections to construct a complete local pair representation

`U[j,k] = SiLU(W_q h_i + W_t t_j + W_g g_k)`.

For every unordered pair of observed edges `j < k`, define the vector quadrilateral / mixed difference

`D[j,k] = U[j,j] + U[k,k] - U[j,k] - U[k,j]`.

Aggregate all local pairwise swap contrasts

`d_swap = mean_{j<k} D[j,k]`

and map this interaction representation through a dedicated projection

`delta_swap = W_swap d_swap`.

The V17 receiver update is

`h_i' = h_i + tanh(g_base) * delta_base + tanh(g_swap) * delta_swap`.

Both gates start at zero. With `g_swap=0`, V17 exactly reduces to the existing ordinary GATv2 adapter after copying the base-path weights.

## Exact properties

1. If the pair representation is additively separable, `U[j,k]=c+f(t_j)+q(g_k)`, every `D[j,k]` is exactly zero.
2. For exactly two incoming edges, swapping the two target features across the fixed geometry slots flips `D[0,1]` exactly: the interaction is not discarded as in V15.
3. A one-edge neighbourhood has no swap pair, so `delta_swap=0` while the ordinary base message remains available.
4. Jointly relabeling all observed incoming edges leaves the mean over unordered swap pairs unchanged.
5. Complexity is `O(M^2 H)` for neighbourhood size `M` and hidden width `H`; no factorial orbit or permanent appears.
6. The swap path is vector valued. It can change the direction of the target-conditioned residual, not merely its scalar magnitude.
7. Both residual gates can receive first-step gradients at zero initialization when their respective paths are nonzero.

## Matched attribution control

The primary capacity-matched control uses the same `W_swap` and second scalar gate but feeds that branch the mean observed nonlinear compatibility representation

`d_control = mean_j U[j,j]`

instead of the mixed difference. It therefore has exactly the same trainable tensors and compute order while lacking the observed-vs-swapped interaction subtraction.

The ordinary one-gate GATv2 adapter remains a second historical reference. The V17 candidate can recover that reference exactly by zeroing the swap gate.

## Prior-art boundary

The mixed-difference operator is **not new**. Functional ANOVA / interaction purification are old, and recent work such as *The Quadrilateral Loss: Additivity as a Measurable Behavior of Dense Neural Networks* (arXiv `2607.20201`) explicitly uses a second-order mixed difference obtained by swapping coordinates. Neural-ANOVA (arXiv `2408.12319`) and other interaction-decomposition methods also occupy the general idea of isolating non-additive effects. Residual branches, counterfactual differences, GATv2, geometry-conditioned protein models and target-aware sequence design are likewise established.

The bounded protein-design search performed for this checkpoint did **not** locate an inspected sequence-design architecture that computes, inside each target-to-binder interface neighbourhood, a shared **vector** representation for all target-feature x geometry pairings, forms all observed-versus-pairwise-swapped vector quadrilateral contrasts, averages those contrasts, and injects the result as a separately zero-started residual while retaining an ordinary GATv2 target path.

That is only a narrow composition hypothesis, not proof of global historical priority.

## Important boundary versus ConTact

ConTact injects an ordinary antigen feature vector multiplied by learned/contact-confidence gates. V17 does not use a scalar confidence to gate the ordinary antigen message. Its second path is itself the counterfactual vector difference between observed and swapped feature/geometry assignments. This is the specific distinction that must survive the next exact prior-art check.

## Fast falsification gate

Before production fitting, verify synthetically that:

- additive pair representations give exactly zero swap residual;
- a two-edge interaction produces nonzero vector contrast and target-row swap flips it exactly;
- one-edge neighbourhoods retain the ordinary base path while the swap branch is zero;
- joint edge relabeling is invariant;
- setting the swap gate to zero exactly recovers the ordinary base adapter;
- candidate and matched-control modes have identical trainable tensors;
- the vector swap branch can change residual direction rather than only rescale the base vector; and
- both gates have nonzero first-step gradient signals on a controlled interaction witness.

Only after those pass should production code be frozen. No protected data may be opened for this gate.
