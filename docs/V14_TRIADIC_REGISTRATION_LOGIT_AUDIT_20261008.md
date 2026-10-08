# V14 triadic registration-purified logit adapter — 2026-10-08

**Status: PLAUSIBLE_COMPOSITION_CANDIDATE. Novelty claim: NONE. No biological fit yet. Original final holdout remains SEALED. V12/V13 negatives remain binding.**

## Why V14

V12 isolated target-feature x geometry registration in a hidden residual but failed its frozen smoke: the learned branch moved, yet registration utility remained essentially zero. An independent audit also showed that a hidden-space centered correction does not guarantee a centered or candidate-specific probability effect after downstream nonlinear decoding.

V13 moved the comparison to candidate-level likelihood ratios, but the exact one-to-one full permutation partition is a matrix-permanent problem and was rejected before training.

V14 therefore keeps the tractable O(20*M^2) registration purification of V12, but moves it directly into the 20-amino-acid logit space and strengthens the null from a two-way target x geometry interaction to a pure three-way interaction: **candidate amino acid x target feature x geometry slot.**

## Candidate computation

At design position i, let `a` index the 20 canonical amino acids, `t_j` the incoming target feature states, and `g_k` the fixed geometry slots. A shared scorer produces `E_i[a,j,k] = s_theta(a, h_i, t_j, g_k)`.

Apply exact three-axis centering, `E3 = H_a E H_t H_g`, removing every constant, one-way, and two-way lower-order component so only the pure `a x t x g` interaction remains.

The observed registration evidence is `r_i[a] = mean_j E3[a,j,j]` and final logits are `L_i[a] = L0_i[a] + tanh(gamma_i) * r_i[a]`, where `L0` is the frozen binder-only/base model logit vector and the gate starts at zero.

No claim is made that logit tilting, softmax, three-way ANOVA, tensor centering, multilinear fusion, or target-conditioned inverse folding is new. The candidate claim is only the protein-design composition that permits target context to alter amino-acid preference solely through a purified candidate-AA x target-feature x geometry-registration interaction.

## Exact nulls

1. Candidate-independent target-feature x geometry effects vanish.
2. Candidate-AA x target effects without geometry vanish.
3. Candidate-AA x geometry effects without target identity vanish.
4. Constant and one-way main effects vanish.
5. Residual logits sum to zero across the 20 amino acids.
6. Zero gate exactly recovers the base logits and base probabilities.
7. Changing only feature-to-geometry registration can change the residual when a genuine three-way interaction exists.

These restrictions are stronger than V12's hidden two-way purification. V14 cannot use a target-geometry signal that is identical for all candidate amino acids; it must explain why the registration changes relative amino-acid preference.

## Why this is not V12 rescue

V12 remains negative under its frozen rule. V14 changes the internal quantity: V12 purified a hidden representation and relied on the downstream ESM head; V14 purifies the candidate-specific 20-AA logit tensor itself. It also removes lower-order `a x t`, `a x g`, and `t x g` terms, not just target-only and geometry-only effects.

## Computational tractability

For neighbourhood size M, the full tensor has `20*M*M` cells. Centering and observed-registration pooling remain O(20*M^2). There is no factorial permutation enumeration and no permanent partition function.

## Bounded prior-art check

Generic three-way ANOVA/tensor centering, logit correction, multilinear fusion, candidate-specific energy models, target-aware inverse folding, multistate scoring, and guided design are established prior art and are excluded from the claim.

A fresh bounded search on 2026-10-08 did not identify a protein sequence-design architecture that explicitly constructs a 20 x M x M candidate-AA/target-feature/geometry tensor, removes all lower-order components by three-axis centering, and injects only the observed registration's pure three-way interaction into 20-AA logits while retaining a separate base path. This is bounded absence only, not proof of global historical novelty.

## Fast falsification gate

Before any biological fit, verify that all lower-order terms are annihilated, a synthetic pure three-way term survives, residual logits sum to zero, joint edge reordering is invariant, re-registration changes the residual, zero gate exactly recovers base probabilities, and complexity is polynomial.

Only if this passes should production code and one tiny predeclared development smoke be written. Do not use protected validation or final holdout.

## Current verdict

V12 remains empirically negative. V13 remains computationally rejected. V14 is the next candidate because it addresses both failures: candidate-specific output-level registration evidence with exact polynomial-time purification.

**Architecture status: PLAUSIBLE_COMPOSITION_CANDIDATE; novelty claim NONE.**
