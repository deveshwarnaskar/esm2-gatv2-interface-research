# V19 pairwise-transition / Hodge-projected inverse-folding successor — freeze — 2026-10-10

**Status: FROZEN FOR EXACT-MECHANISM AUDIT + ONE INDEPENDENT-SOURCE GATE. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

## Failure mechanism being addressed

The direct bZIP54 V19 gate recovered strong target information while remaining tied to a normalized 20-AA design distribution: bait-macro target-profile Spearman was A=0.0000, B=0.2039113, C=0.1821624, D=0.1800206. C beat target-independent A by +0.18216 (95% bootstrap +0.13895 to +0.22601) and in 91.18% of held-out baits. The only frozen advancement check that failed was C being within 0.02 of scalar B: the gap was -0.0217488, missing by 0.0017488.

This points to a narrow representational bottleneck: the scalar comparator can model the ordered transition `(w,m)` jointly, whereas the V19 state potential predicts a mutation only as `E(m)-E(w)`.

## Algebraic rejection of the stationary-transition detour

A directed 20x20 transition matrix followed only by a stationary distribution does **not** solve this bottleneck if mutation effects are evaluated as `log pi_m-log pi_w`: those log-odds are still an integrable state potential. Hidden non-reversible cycles can be invisible to the final pairwise log-odds. Therefore the stationary-distribution idea is rejected algebraically before training and is not the successor.

## Successor architecture

For context `(B,i,T)`, a shared pairwise transition network emits directed scores `G_i(a,b|B,T)` for all ordered amino-acid pairs. Antisymmetrize:

`A_i(a,b) = 0.5 * [G_i(a,b)-G_i(b,a)]`.

Project this complete directed edge flow onto its globally consistent amino-acid potential (the gradient/HodgeRank component). With the gauge `mean_a H_i(a)=0`, the complete-graph projection has the closed form

`H_i(a|B,T) = mean_b A_i(b,a|B,T)`.

The projected mutation effect is

`D_H(w->m,T) = H_i(m|B,T)-H_i(w|B,T)`.

The actual design distribution is the same normalized distribution used for generation:

`P_i(a|B,T) = softmax_a[log P0_i(a|B) + beta * H_i(a|B,T)]`.

`P0` is the frozen structure-compatible prior (official ProteinMPNN in the eventual architecture). No auxiliary target classifier is allowed. Pairwise transition structure can influence generation only through the conservative projection `H`; cyclic/non-integrable edge components are discarded rather than allowed to become an auxiliary escape path.

## Why this is not just another width/depth tweak

The successor changes the representation class before the normalized 20-AA logits: a pair-conditioned transition field is learned first and then mathematically projected into the closest integrable state potential. This directly targets the observed scalar-B advantage for joint `(w,m)` representation while preserving a valid one-site amino-acid probability distribution.

## Prior-art boundary

Broad components are established and are NOT novelty: ProteinMPNN/inverse folding; target-aware design; pairwise amino-acid models/MRFs; preference optimization; mutation-effect prediction; Hodge decomposition/HodgeRank; contrastive/multitarget binder design. CarbonDesign, for example, uses pairwise amino-acid terms in an MRF-like sequence module, and HodgeRank is an established projection of pairwise edge flows into global rankings.

The only potentially novel conjunction worth auditing is: **target-conditioned ordered amino-acid mutation-transition scoring, supervised by experimentally repeated target-specific mutation effects, followed by an explicit Hodge conservative projection whose node potential is inserted into the same normalized inverse-folding distribution used for generation.** A full-text/code collision kills the novelty claim immediately.

## One prospective independent-source gate

Do not retune on bZIP54. Use the independent 2024 JUN/bZIP repeated-partner mutation study already pinned in the repository as development/external evidence, with the limitation that this source was previously inspected for a different structural-context question and is not a pristine final holdout.

Use only the source's direct measured mutation-effect endpoint and predeclare a family/partner-separated split before fitting. Compare equal-budget models:

- A: target-independent normalized amino-acid potential.
- B: target-aware scalar ordered `(w,m)` scorer.
- C: original V19 direct state-potential model.
- H: pairwise-transition network -> Hodge conservative projection -> normalized 20-AA distribution.

Primary metric: partner/family-macro target-profile rank correlation on held-out target contexts. Also report centered profile RMSE and target-choice accuracy descriptively.

Advance H only if all are true: (1) H beats original V19 C; (2) H is within 0.02 of scalar B; (3) H beats target-independent A with bootstrap lower bound >0; (4) H beats C in >=60% of held-out units. Thresholds must not be changed after results.

A pass permits an exact full-text/code novelty audit and then a genuinely independent-family confirmation. A failure preserves the V19 direct near-miss and stops this pairwise-projection successor; do not make H2 by tuning width/loss on the same JUN endpoint.
