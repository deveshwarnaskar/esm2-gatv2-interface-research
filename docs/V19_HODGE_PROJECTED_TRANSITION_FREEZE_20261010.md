# V19 Hodge-projected transition-field successor — freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

## Motivation from the two completed V19 gates

The direct normalized state-energy V19 gate produced strong target dependence but missed the scalar-transition capability tolerance by only `0.0017488434` beyond the frozen boundary. The subsequent separate Hodge-nuisance channel improved quantitative RMSE but did not improve the generative state branch. Therefore the next bounded hypothesis is not another nuisance head: let an expressive pairwise transition field learn the mutation data, and obtain the sequence-generative state potential as its exact Hodge gradient projection.

This directly tests whether V19's remaining gap comes from **parameterizing the integrable state field too early** rather than from the requirement that the final generator itself be integrable.

## Raw transition field

For context `x=(B,i,T)`, a parameter-budget-matched network emits the complete ordered 20x20 amino-acid transition matrix in one forward pass:

`z(x) = tanh(W1 x + b1)`, with hidden width **16**;

`F_ab(x) = reshape(W2 z + b2)_[a,b]`.

This model has approximately the same trainable parameter budget as the accepted scalar B control: `64*16+16 + 16*400+400 = 7,840` parameters before counting no additional candidate embeddings, versus approximately 7.6k for B. No architecture-width search is allowed.

## Exact Hodge projection to the generative potential

First take the antisymmetric mutation edge flow

`A_ab(x) = (F_ab(x) - F_ba(x))/2`.

On the complete 20-amino-acid graph define row divergence

`rho_a(x) = sum_b A_ab(x)`.

The least-squares Hodge gradient potential in the zero-mean gauge is

`E_a(x) = -rho_a(x)/20`.

The integrable mutation score is therefore

`G_ab(x) = E_b(x)-E_a(x) = [rho_a(x)-rho_b(x)]/20`.

The remainder

`N_ab(x) = F_ab(x)-G_ab(x)`

contains the symmetric transition component plus the divergence-free/cyclic component of the antisymmetric flow. It is a measurement nuisance and is **never** permitted to enter sequence generation.

## Normalized sequence-design distribution

The only design distribution is

`P_i(a|B,T) = softmax_a[log P0_i(a|B) + E_a(B,i,T)]`.

Thus the generated amino-acid probabilities are mathematically integrable state scores even though the training network is free to model richer pairwise transition effects.

## Coupled supervision

For measured mutation `w -> m` over the 54-target panel:

- centered quantitative MSE is applied to the raw transition prediction `F_wm(T)`;
- measured target-choice cross-entropy is applied **only** to the Hodge-gradient score `G_wm(T)`.

Therefore target-identifiability gradients must move the exact Hodge-projected state potential used by the normalized generator. The raw transition residual cannot win the target-choice task on its own.

## Exact prior-art boundary checked before fit

Known and excluded from any novelty claim:

- PPIFormer and DSSA-PPI already predict mutation effects from WT/mutant residue log-odds or residue logits;
- JanusDDG and other mutation predictors enforce antisymmetry/transitivity/state-function behavior;
- HodgeRank decomposes pairwise comparison edge flows into gradient and cyclic/divergence-free components;
- target-conditioned inverse folding and affinity/preference-guided inverse folding are established;
- generic multi-task, residual, and nuisance-variable learning are established.

A bounded literature/code search on 2026-10-10 did **not** locate an inspected protein-design model that learns a complete target-conditioned amino-acid transition field, Hodge-projects that field to an integrable 20-state potential, uses only that projected potential inside a normalized inverse-folding distribution, and attaches measured target-choice supervision specifically to the projected generative component while leaving non-integrable transition structure as measurement-only nuisance. This is only a potential exact-conjunction novelty candidate; it is not a historical novelty claim.

## Frozen development data and controls

Reuse exactly the accepted direct-gate development source and folds: 4,717 complete bZIP54 mutation panels x 54 measured targets, frozen ESM2-8M representation, six whole-bait held-out folds, seed `20261010`, Adam `1e-3`, weight decay `1e-4`, 8 epochs, panel batch size 64, no early stopping or search.

Reference A/B/C per-bait results come from the accepted protocol-conformant V19 direct gate on the identical folds. They are not refit or altered.

Report separately:

- `P_state`: target profiles from the Hodge-gradient score `G_wm`; this is the generative component;
- `P_total`: target profiles from raw `F_wm`; this is measurement-only capability.

## Frozen advancement rule

Advance only if all are true:

1. `P_state - A >= +0.05` bait-macro target-profile Spearman and the paired bait bootstrap lower bound is above zero;
2. `P_state` is within `0.02` Spearman of scalar B;
3. `P_state` exceeds the accepted state-only V19 C value `0.18216243323007505`;
4. `P_total` centered-profile RMSE is no worse than accepted scalar B `0.8038595958667643`;
5. `P_state` beats A in at least 70% of held-out baits;
6. numerical Hodge diagnostics verify mean state potential approximately zero and the antisymmetric residual after subtracting `G` has near-zero row divergence.

Do not change these criteria after fitting. A pass would establish the primary **conditional architecture candidate** and justify independent-family confirmation plus full novelty audit. It would still not prove historical novelty or prospective wet-lab improvement.
