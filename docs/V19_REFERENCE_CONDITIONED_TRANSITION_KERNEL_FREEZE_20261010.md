# V19 reference-conditioned transition-kernel successor — freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

## Evidence motivating the successor

The corrected direct V19 state-potential model recovered strong target-specific signal on the bZIP54 development matrix but narrowly trailed the unconstrained scalar transition scorer. The later Hodge-projected transition experiment made the bottleneck clearer: its raw target-conditioned 20x20 transition field reached bait-macro target-profile Spearman `0.215340`, above scalar B (`0.203911`), while the Hodge-projected generative state potential fell to `0.163661`. Thus the experimentally useful signal is specifically in the non-integrable ordered transition field and is lost when forced into one absolute amino-acid potential.

## Architecture

For residue context `(B,i,T)` and the current/reference amino acid `w`, a shared target-aware network emits directed mutation scores

`q_i(w -> a | B,T)`

for all 20 candidate next amino acids `a`. The diagonal score is fixed by gauge to `q_i(w -> w)=0`.

The frozen structure-compatible prior is `P0_i(a|B)` (official ProteinMPNN in the eventual full architecture). The actual design/refinement distribution is

`K_i(a | w,B,T) = softmax_a[ log P0_i(a|B) + q_i(w -> a | B,T) ]`.

This is a normalized 20-amino-acid distribution directly usable to mutate/refine a ProteinMPNN-compatible sequence. It is **reference-conditioned** rather than an absolute one-site state distribution.

For an observed substitution `w -> m`, the mutation log-odds under the same design kernel are

`D_K(T;w->m) = log K_i(m|w,B,T) - log K_i(w|w,B,T)`

`= [log P0_i(m|B)-log P0_i(w|B)] + q_i(w->m|B,T)`

because `q_i(w->w)=0` and the row-softmax normalizer cancels. Therefore cross-target target-ranking is driven by exactly the same directed transition score used by the generator; there is no auxiliary classifier or detached reward head.

## Cheap mechanism gate

Use exactly the same pinned bZIP54 development cohort as the corrected V19 gate: 4,717 complete single-AA mutation panels x 54 measured targets, six whole-bait held-out folds, frozen ESM-2 8M representations, seed `20261010`, Adam `lr=1e-3`, weight decay `1e-4`, 8 epochs, batch 64, and the same outcome-free 32 site + 16 bait + 16 target representation.

Model K uses the same small 64->16 context projection and 16->400 ordered-pair output budget as the successful raw transition field. Set the 20 diagonal transition scores to exactly zero before any loss or design distribution is computed. Train observed off-diagonal `q(w->m)` with the same centered quantitative MSE plus target-choice CE/log(54), both acting on the directed transition score that defines the design-kernel odds.

Controls are read from the already frozen corrected V19 result: B scalar transition scorer and C direct V19 state-potential model. No hyperparameter tuning is allowed.

Primary metric: bait-macro Spearman across each mutation's 54 target effects. Also report centered-profile RMSE and measured-top-target top-1.

Advance K only if all are true:
1. K >= C + 0.01 bait-macro Spearman;
2. K is within 0.01 of scalar B, or exceeds B;
3. paired bait bootstrap 95% lower bound for K-C is > 0;
4. K beats C in at least 60% of held-out baits;
5. kernel rows sum to one within `1e-6`, diagonal gauge is exact, and for at least 100 random contexts the computed kernel mutation log-odds equal `delta_log_P0 + q(w->m)` within `1e-6`.

A pass freezes this as the primary **architecture candidate**, not a novelty claim. It then requires exact-mechanism full-text/code prior-art audit and independent-family confirmation. A failure stops this exact reference-conditioned kernel; do not tune width, epochs, loss weights, thresholds, or split on the same bZIP54 endpoint.

## Prior-art boundary

Broad ingredients are known and not novelty: ProteinMPNN/inverse folding, DMS-trained mutation-effect predictors, directional amino-acid substitution matrices, Markov/MCMC sequence refinement, target-aware binder design, and normalized amino-acid softmax heads. The only potentially claimable conjunction is narrower: **a target-conditioned neural ordered-mutation field learned from repeated same-mutation/different-target experimental effects, inserted as a reference-residue-conditioned correction to a frozen structural inverse-folding prior, with experimental supervision and generation tied through the exact same normalized kernel log-odds.** Exact-mechanism collision search remains mandatory before any novelty claim.
