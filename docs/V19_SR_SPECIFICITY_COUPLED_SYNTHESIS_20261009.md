# V19-SR specificity-coupled sign-reversal synthesis — 2026-10-09

**Status: LEADING CONDITIONAL CANDIDATE. Novelty claim: NONE. Biological validation: NOT YET. Original validation/final holdout and V8 confirmation remain SEALED.**

This synthesis combines two independently developed post-V18 ideas without overwriting either branch: (1) the specificity-coupled likelihood-ratio architecture on `research/v19-specificity-coupled-likelihood-20261009`, and (2) the sign-reversal identifiability construction on this branch.

## Core architecture

At binder position `i`, for amino acid `a`, binder context `B`, and partner/target `T`:

`P_i(a|B,T) = P0_i(a|B) * exp(q_i(a|B) + r_i(a|B,T)) / Z_i(T)`

where `P0` is frozen target-free prior, `q` is target-independent quality/fold preference, and `r` is the partner-specific 20-AA residual. The emitted distribution itself is the design model; there is no auxiliary specificity classifier.

For a same-study sign-reversal mutation `w -> m` measured with an increasing partner `T+` and decreasing partner `T-`, define

`D(T) = log P_i(m|B,T) - log P_i(w|B,T)`.

The primary measured supervision is the ordinal constraint `D(T+) > D(T-)`. Because mutant-vs-WT log odds cancel the softmax partition within each target, and the same mutation is contrasted across targets, `P0` and `q` cancel exactly. The ranking signal therefore identifies only the partner-specific residual difference:

`D(T+) - D(T-) = [r_m(T+) - r_w(T+)] - [r_m(T-) - r_w(T-)]`.

Partner-panel centering `mean_T r_i(a|B,T)=0` fixes the additive residual gauge.

## Why this is currently stronger than either idea alone

The pure specificity-coupled candidate had a data problem: arbitrary alternative targets are not experimentally verified non-binders. The IntAct same-study sign-reversal set supplies measured partner-differential supervision without inventing non-binding labels or quantitative assay magnitudes.

The pure sign-reversal candidate risked looking like another generic partner-conditioned mutation scorer. Tying the supervision directly to the **same normalized 20-AA distribution used for sequence design**, with an exact frozen-prior/quality cancellation identity and no separate discriminator, makes the mechanism narrower and more falsifiable.

V8 already showed the IntAct partner signal is learnable: its independent-partner control substantially beat the partner-blind model. V19-SR therefore starts from a demonstrated signal rather than another geometry operator whose endpoint was nearly silent.

## Mandatory controls

- V8 independent-partner scorer B remains the primary capability baseline.
- A target-independent normalized 20-AA residual is the anti-shortcut control.
- A normalized distribution with an auxiliary partner classifier is a control for the no-auxiliary-head claim.
- Family separation must hold on both mutated-protein and partner sides.
- Do not open the V8 sealed confirmation partition for model selection.

## Prior-art boundary

Generic partner-specific mutation prediction, target-aware inverse folding, 20-AA logits, likelihood ratios, conditional EBMs, ranking losses, residual centering, and same-mutation cross-partner analysis are prior art. The narrow possible contribution is only the exact conjunction of measured same-study sign-reversal supervision with a normalized inverse-folding distribution whose target-specific residual is algebraically identifiable because all target-independent terms cancel from the primary contrast.

A bounded web search on 2026-10-09 did not return an obvious exact match for that conjunction; this is not proof of historical novelty. Full-text/code collision audit remains required before any novelty wording.

## Immediate decision

Treat V19-SR as the **leading conditional architecture candidate** for the next implementation gate. Do not reopen V12-V18 or invent another geometry-pooling V20 first. The next fast test should reuse the frozen V8 train/development split and embeddings, implement the normalized 20-AA residual, and compare against V8-B without touching sealed confirmation or protected holdout data.
