# V19 transition-stationary successor — freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

## Why this successor exists

The corrected bZIP54 V19 direct gate at `45591cd3ebb98b93efbb71dff51d9b7cce15c6ee` passed four of five preregistered checks. The coupled normalized 20-AA energy recovered strong held-out target-ranking signal, but trailed the unconstrained target-aware scalar transition scorer by `0.021748843445115598` bait-macro Spearman, missing the frozen within-0.02 tolerance by only `0.0017488434451155976`.

The failure mode is therefore specific: useful information appears to live in an ordered mutation transition representation `(w -> m)` that the direct state-potential parameterization only partly retains. The successor must preserve that transition representation while forcing the final prediction to remain a normalized 20-amino-acid design distribution.

## Architecture: stationary transition coupling

For residue context `(B,i,T)`, let the frozen structural prior be `P0_i(a|B)` and let a shared target-aware transition network produce a scalar

`q_i(w -> m | B,T)`

for each ordered amino-acid pair. `q` uses the same sequence/context inputs available to the scalar control, but it is not itself the design output.

Construct a 20-state row-stochastic mutation kernel

`K_i(m | w,B,T) = softmax_m[ log P0_i(m|B) + q_i(w -> m | B,T) ]`.

The final amino-acid design distribution is the unique stationary distribution

`pi_i(B,T) = pi_i(B,T) K_i(B,T)`

with `sum_a pi_i(a)=1`.

Use deterministic power iteration from `P0` until max absolute change < `1e-8`, with a hard cap of 100 iterations. If convergence is not reached, the panel is an implementation failure, not a model result.

The predicted mutation effect is tied to the same final design distribution:

`D_hat(T; w->m) = log pi_i(m|B,T) - log pi_i(w|B,T)`.

No auxiliary target classifier, post-hoc reward, separate mutation-effect head, or detached scalar-score loss is allowed.

## Required invariants

1. If `q=0`, every row of `K` equals `P0`, so the stationary design distribution is exactly `pi=P0`.
2. If `q` is target-independent, `pi` is target-independent.
3. Adding an arbitrary row scalar `c(w,B,T)` to all candidate `m` logits cancels in the row softmax.
4. The target-choice gradient must flow through `pi`; it cannot be satisfied by a separate predictor.
5. The output is a normalized 20-AA distribution usable directly for sequence design.

## Cheap development gate

Use the same pinned bZIP54 development matrix only for a **mechanism bridge** test, not as new biological confirmation. Reuse the exact 4,717 complete panels, 54 targets, six whole-bait held-out folds, frozen ESM2 representations, seed, optimizer, epochs, batch size, centered quantitative loss and target-choice loss from the corrected direct gate. Do not open V8 confirmation or project validation/final holdouts.

Controls:
- B: the existing unconstrained scalar transition scorer.
- C: the corrected direct V19 normalized state-potential model from the completed gate.
- E: the new stationary-transition model above.

Primary metric: bait-macro Spearman across each mutation's 54 measured target effects.

Advance this mechanism bridge only if all are true:
1. E >= C + 0.005 bait-macro Spearman;
2. E is within 0.01 of scalar B;
3. E beats C in at least 60% of held-out baits;
4. paired bait bootstrap 95% lower bound for E-C is > 0;
5. q=0 numerical sanity recovers `pi=P0` to max absolute error <= 1e-6 on at least 100 random contexts.

A pass does not establish independent-family generalization or historical novelty. It only justifies taking this architecture to an independent experimental dataset and a full exact-mechanism prior-art audit. A failure stops this transition-stationary parameterization; do not tune thresholds or power-iteration settings after seeing the result.

## Prior-art status before fit

Broad ingredients are already known and are not novelty: Markov chains/MCMC in protein design, stationary amino-acid distributions in protein evolution, transition matrices, target-aware mutation scoring, ProteinMPNN-style structural priors, and normalized inverse-folding distributions. The only potentially claimable conjunction is much narrower: a target-conditioned neural ordered-mutation kernel, anchored to a frozen inverse-folding prior, whose stationary distribution itself is the 20-AA design head and whose cross-target experimental mutation supervision acts only through stationary log-odds. That exact conjunction must survive a dedicated literature/code audit before any novelty claim.
