# V19 integrable-state + Hodge-nuisance successor — freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. This is a failure-motivated successor to the borderline V19 direct gate. V8 confirmation and original validation/final holdout remain SEALED.**

## Failure mechanism being addressed

The accepted V19 direct gate showed strong target dependence but formally failed only the frozen capability-tolerance check: normalized state-energy C achieved bait-macro target-profile Spearman `0.182162` versus `0.203911` for unconstrained scalar B, a gap of `0.021749` against the allowed `0.020000`. C beat the target-independent control by `+0.182162` with bootstrap CI `[+0.138948,+0.226013]` and beat A on 91.18% of held-out baits.

The architectural difference is identifiable. C must represent every mutation effect as a difference of amino-acid **state potentials**, `E_m-E_w`, because those same 20 state energies define a normalized sequence-design distribution. B may model an arbitrary `(w,m,target)` transition. The successor therefore retains the integrable generative state potential and gives measurement-specific, non-integrable transition effects a separate nuisance channel that is mathematically forbidden from entering generation.

## Generative state potential

For context `x=(B,i,T)` and amino acid `a`, the target-conditioned state network outputs `E_a(x)`.

The only sequence-design distribution is

`P_i(a|B,T) = softmax_a[log P0_i(a|B) + E_a(B,i,T)]`.

`P0` remains the frozen target-independent structural prior in the eventual architecture. No nuisance term and no auxiliary classifier can alter these 20 generative logits.

For mutation `w -> m`, the generative target-dependent mutation score is

`G_wm(x) = E_m(x) - E_w(x)`.

The measured target-choice cross-entropy is computed **only from `G_wm`**, so the target-identifiability gradient must improve the same state energies used for generation.

## Hodge-orthogonal mutation nuisance

Experimental mutation measurements can contain pair-specific transition effects that cannot be represented by a single 20-state potential. Introduce an antisymmetric edge nuisance `N_ab(x)` over the complete 20-amino-acid graph.

A context network emits coefficients for **8 learned skew-symmetric edge bases**. Every learned raw basis `Q^(r)` is projected onto the divergence-free Hodge subspace before use:

`A^(r) = (Q^(r) - Q^(r)^T)/2`

`rho_a^(r) = sum_b A_ab^(r)`

`Grad_ab^(r) = (rho_a^(r) - rho_b^(r))/20`

`K_ab^(r) = A_ab^(r) - Grad_ab^(r)`.

Thus `K_ab=-K_ba` and `sum_b K_ab=0`. On the complete amino-acid graph this makes each nuisance basis orthogonal to every gradient/state-potential edge flow. For context coefficients `c_r(x)`,

`N_ab(x) = sum_r c_r(x) K_ab^(r)`.

The quantitative mutation predictor is

`Yhat_wm(x) = G_wm(x) + N_wm(x)`.

Only `Yhat` receives the centered quantitative MSE. `N` is excluded from target-choice CE and excluded from the normalized design distribution.

## Why this is not an SR3 width/depth retune

No width, epoch count, optimizer, split, source, threshold, or V19 state-energy readout is tuned from the borderline result. The new mechanism introduces a mathematically distinct evidence decomposition: integrable state signal for generation plus an orthogonal non-integrable measurement nuisance. It directly addresses the observed state-versus-transition expressivity gap.

## Bounded prior-art boundary before fit

Already-known ingredients cannot be claimed as novelty:

- target-conditioned inverse folding and 20-AA normalized logits;
- mutation effects computed from WT/mutant residue log-odds (PPIFormer/DSSA-PPI and related work);
- antisymmetry/transitivity/state-function constraints for mutation prediction (including JanusDDG);
- Hodge decomposition of pairwise comparisons into gradient and cyclic/divergence-free components (HodgeRank);
- generic mixed-effects Hodge ranking and nuisance/random effects;
- target-aware mutation prediction and affinity-guided design.

A bounded 2026-10-10 literature/code search did **not** locate an exact protein-design architecture combining all of: (1) a target-conditioned normalized inverse-folding state potential, (2) measured target-choice supervision attached only to that generative potential, (3) a jointly trained Hodge-orthogonal non-integrable amino-acid mutation nuisance, and (4) nuisance explicitly excluded from sequence generation. This absence is not proof of historical novelty; full-text/code/patent audit remains required before novelty wording.

## Frozen development gate

Reuse the exact 4,717 bZIP54 complete mutation panels, frozen ESM2 representation, six held-out-bait folds, seed, optimizer, 8 epochs, batch size and within-panel centered MSE from the accepted direct gate. This is iterative development evidence, **not independent confirmation**.

Compare:

- A: frozen target-independent state-energy control;
- B: target-aware scalar transition scorer;
- C: original V19 coupled state-only architecture;
- H: new integrable-state + Hodge-nuisance architecture.

For H report two predictions separately: `H_state = G_wm`, which is the sequence-generative component, and `H_total = G_wm + N_wm`, which is the measurement model.

Advance this successor only if all are true:

1. `H_state` beats A by at least `+0.05` bait-macro target-profile Spearman and the paired bootstrap lower bound is above zero;
2. `H_state` is within `0.02` Spearman of scalar B — the same tolerance that V19 C narrowly missed;
3. `H_state` exceeds the accepted C result (`0.18216243323007505`) on the identical frozen folds;
4. `H_total` centered-profile RMSE is no worse than B's accepted `0.8038595958667643`;
5. H-state beats A in at least 70% of held-out baits.

Do not widen thresholds after the result. A pass makes this the primary **conditional architecture candidate**, not a proven novel architecture. A fail preserves the result and stops this exact successor on bZIP54.
