# Experimental-residual target-switch inverse-folding candidate — freeze — 2026-10-10

**Status: architecture candidate frozen for falsification. Novelty claim: NONE. Protected validation/final holdout and V8 confirmation remain SEALED.**

## Why this candidate

The previous search established three useful facts: (1) partner-specific signal is learnable (V8-B), (2) released target-specific predictors can substantially overestimate experimental specificity in bZIP54 synthetic designs, and (3) local partner structural context tracks measured partner-specific mutation-profile changes in JUN, although that structural gate failed its preregistered coverage minimum. Sequential experimental-survival did not replicate on EGFR and is not part of this candidate.

The new candidate therefore targets a narrower failure mode: **the target-specific prediction-to-experiment residual itself**, rather than generic binding, affinity, developability, uncertainty, or survival.

## Architecture

For binder backbone `B`, target `T`, position `i`, and amino acid `a`, start from a frozen structure-compatible prior:

`L0_i(a|B) = log P0_i(a|B)`.

A frozen target-aware scorer provides a baseline target term:

`S_i(a|B,T)`.

A trainable experimental-residual field produces a 20-amino-acid correction:

`R_i(a|B,T)`.

The actual design distribution is one normalized distribution, not a post-hoc filter:

`P_i(a|B,T) = softmax_a[L0_i(a|B) + alpha*S_i(a|B,T) + beta*R_i(a|B,T)]`.

`R` is constrained to be target-centered over the training partner panel so target-independent quality shortcuts cannot be stored in the residual:

`mean_T R_i(a|B,T) = 0`.

## Experimental-residual supervision

For an experimentally measured mutation `w -> m` against target `T`, define the baseline predicted mutation effect:

`D_base(T) = [S_i(m|B,T)-S_i(w|B,T)]`.

Let `D_exp(T)` be the measured partner-specific mutation effect or ordinal proxy from the public experiment. The residual target is:

`E(T) = D_exp(T) - D_base(T)`.

For the same mutation measured against two targets `T1,T2`, train the residual field on the counterfactual target switch:

`E(T1)-E(T2) = ([R_m-R_w]_{T1} - [R_m-R_w]_{T2})`.

This paired contrast cancels binder-only terms and isolates the experimentally observed error in target specificity. No auxiliary success classifier is allowed to bypass the amino-acid logits.

## Intended novelty boundary

The broad ingredients are not novel: inverse folding, target-aware sequence design, property guidance, discriminator-guided inverse folding, preference optimization, residual learning, and multi-objective design are prior art. The only potentially novel claim worth testing is the exact conjunction of:

1. learning **experimental prediction residuals**, not absolute property labels;
2. using **same-mutation cross-target counterfactual contrasts** so target-independent terms cancel;
3. constraining the residual to a **target-centered 20-aa energy field**;
4. applying that residual **inside the same normalized inverse-folding distribution** used for sequence generation.

If exact-mechanism prior art is found, reject before expensive training.

## First go/no-go gate

Use the public bZIP54 mutation network as the development source once the full mutation table is pinned. Freeze partner/family splits before fitting. Keep the published/source predictor frozen and train only the residual field.

Primary comparison: frozen baseline target-aware predictor versus baseline plus `R`, evaluated on held-out partner groups using partner-macro ranking/log-loss style metrics appropriate to the released assay scale.

Advance only if all are true:

- residual correction improves the frozen baseline on the primary held-out metric;
- improvement is positive for a clear majority of held-out partner groups;
- paired bootstrap interval for the improvement excludes zero;
- target-shuffled residual supervision collapses the gain;
- target-independent residual control does not match the gain.

Do not use the already-inspected bZIP54 synthetic-design table as a clean model-selection holdout. It may only be used later as retrospective/external evidence with that limitation stated explicitly.

## Stop rule

If the exact-mechanism prior-art audit collides, or the first family-separated residual gate fails, stop this candidate. Do not tune thresholds or invent a V-next head on the same evidence.
