# V17 linear swap-contrast aggregation collapse — 2026-10-09

**Status: REJECT_V17_BEFORE_FIT. Novelty claim: NONE. No biological fit performed. Original validation/final holdout and V8 confirmation remain SEALED. All earlier negative checkpoints remain binding.**

## Exact identity

V17 proposed the vector pair contrast

`D[j,k] = U[j,j] + U[k,k] - U[j,k] - U[k,j]`

and then linearly averaged `D[j,k]` over every unordered pair `j < k`.

For a neighbourhood of size `M`, that average has the exact closed form

`mean_{j<k} D[j,k] = 2M/(M-1) * (mean_j U[j,j] - mean_{j,k} U[j,k])`.

The right-hand side is only a neighbourhood-size-dependent scalar multiple of the observed diagonal minus the all-pairs mean. It is also exactly proportional to diagonal pooling after row/column double centering of the same pair tensor.

Therefore the apparently pairwise vector swap branch does **not** define a new interaction representation after its linear mean aggregation. It collapses to the same centered-registration statistic family already explored by the V12 route, followed by a projection and scalar gate.

## Numerical verifier

`scripts/research_audit/verify_v17_linear_collapse.py` checks random vector-valued pair tensors for neighbourhood sizes 2 through 8.

Maximum absolute error across the audit: `1.3322676295501878e-15`.

This is floating-point zero and verifies the symbolic identity.

## Consequence

The V17 branch still has useful engineering properties: the ordinary GATv2 base path is preserved, the two-edge sign flip exists before aggregation, and the second branch is vector-valued. But those facts do not rescue the headline mechanism because the **specific linear all-pairs aggregation discards the pair-resolved structure and reduces to a previously occupied centered-registration residual**.

Do not spend compute fitting V17 as the main architecture and do not reinterpret a later base-path improvement as evidence for the swap mechanism.

The uncommitted production prototype already present in the worktree is left untouched; this rejection is based on the frozen mathematical specification, not on model outcomes.

## Successor constraint

A successor may keep the exact mixed-difference `D[j,k]`, but it must preserve pair-resolved information through a permutation-invariant **nonlinear** aggregation before the final receiver residual. A plain sum/mean, any fixed linear combination symmetric over all unordered pairs, or any equivalent diagonal-minus-grand-mean reduction is disallowed.

The next candidate must be checked algebraically for reduction to V12/V17 before any training.
