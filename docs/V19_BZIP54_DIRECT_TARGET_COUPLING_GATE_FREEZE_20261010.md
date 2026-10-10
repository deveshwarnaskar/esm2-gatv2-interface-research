# V19 direct measured target-coupling gate on bZIP54 — freeze — 2026-10-10

**Status: FROZEN BEFORE FIT. Novelty claim: NONE. Same source as the failed residual gate but a different, predeclared endpoint. V8 confirmation and original project validation/final holdout remain SEALED.**

## Why this is a legitimate V19 successor

V19's original bottleneck was the absence of defensible measured alternative targets. GSE306110 now provides direct quantitative mutation effects for the same substitution across a 54-member target panel. This permits the originally intended test: the **same target-dependent amino-acid energy tensor** must both define the normalized sequence-design distribution and explain which measured target context makes a mutation favorable.

The failed experimental-residual gate is not retuned here. This gate does not use `experiment - source predictor` residuals at all; it uses direct measured `dLFC` target profiles.

## Cohort

Use the same pinned GSE306110 Table S1 bytes (SHA256 `fc83694a9197a92f4335dce4819d866346d726dbffbc5cdf27693a26a44ac9c2`) and source QC frozen in the prior gate. Exclude ATF7 bait, retain canonical single-AA substitutions with finite `dLFC`, and retain mutation identities with all 54 measured partner contexts. The previous count-only audit yielded 4,717 such mutation identities; no effect-size filtering is allowed.

## Frozen representation

Use frozen ESM-2 8M (`esm2_t6_8M_UR50D`, layer 6):

- mean-pooled WT bait embedding;
- WT bait residue embedding at the mutated position;
- mean-pooled partner/target embedding.

Reduce these frozen embeddings without assay outcomes using SVD/PCA to 16 bait-global, 32 site, and 16 partner dimensions, respectively. Concatenate to a 64-D context vector. Candidate amino acids use a learned 16-D embedding.

The held-out bait sequence is allowed as input because sequence is known at design time; its assay outcomes are not used to fit the fold model.

## V19 energy model

For context `(B,i,T)` and candidate amino acid `a`, a shared context network produces `h`, and a candidate-conditioned energy network emits `E_i(a;B,T)`. All 20 amino acids are evaluated through the same energy network.

The actual design distribution is

`P_i(a|B,T) = softmax_a[log P0_i(a|B) + E_i(a;B,T)]`.

`P0` is the frozen target-independent structural prior in the eventual architecture (official ProteinMPNN). For this mutation-effect gate it does not need to be numerically estimated, because for mutation `w -> m`

`D_hat(T) = log P_i(m|B,T) - log P_i(w|B,T)`

and all target-independent `P0` terms are constant across alternative targets. The target-dependent part is exactly `E_m(T)-E_w(T)`.

No auxiliary target classifier is allowed.

## Frozen coupled objective

For each mutation panel with measured effects `y_T = dLFC(T)` over all 54 targets, the same predicted energy difference `D_hat(T)` receives two losses:

1. direct quantitative loss: mean squared error between `D_hat(T)` and `y_T`;
2. measured target-choice loss: cross-entropy from `softmax(y_T)` to `softmax(D_hat(T))`, divided by `log(54)`.

Total V19 loss = `MSE + normalized_target_choice_CE`.

Thus the target-identifiability gradient cannot live in a separate predictor: it must change the same amino-acid energies used by the normalized design distribution.

## Frozen controls

- **A target-independent normalized energy:** same V19 architecture but partner embedding is zeroed. It cannot represent target-specific mutation effects.
- **B target-aware scalar scorer:** same frozen ESM context and comparable hidden width; WT and mutant amino-acid embeddings are supplied to a direct scalar mutation-effect MLP. It receives the same MSE + target-choice loss but cannot generate a normalized 20-AA design distribution.
- **C V19 coupled normalized energy:** the proposed architecture above.
- **D V19 MSE-only ablation:** identical to C but removes the target-choice term. This tests whether the exact coupling contributes beyond ordinary target-aware regression.

## Frozen optimization and split

Baits are sorted alphabetically (after ATF7 exclusion) and assigned round-robin to 6 folds. Each fold holds out 8-9 entire mutated bZIP baits; all mutations from those baits are unseen in fitting. Partners remain the measured 54-target panel.

Fixed seed `20261010`; Adam `lr=1e-3`, weight decay `1e-4`, 8 epochs, mutation-panel batch size 64. No early stopping or hyperparameter search.

## Primary evaluation

For every held-out mutation, compute Spearman correlation across its 54 measured targets between `D_hat(T)` and `dLFC(T)`. Average first within held-out bait, then macro-average equally across held-out baits.

Also report row RMSE and measured-top-target top-1 accuracy descriptively.

Use a deterministic 20,000-resample bait bootstrap for paired differences.

## Advancement rule

Advance the V19 direct target-coupled architecture only if all are true:

1. C beats target-independent A by at least **+0.05** bait-macro target-profile Spearman and the 95% bootstrap lower bound is above zero;
2. C is not materially worse than scalar B: C Spearman is within **0.02** of B;
3. C beats MSE-only D on bait-macro target-profile Spearman and the paired mean difference is positive;
4. C beats A in at least **70%** of held-out baits.

A pass still does not prove historical novelty or cross-family generalization. It would justify freezing V19 as the primary architecture and moving to exact full-text/code prior-art audit plus independent-family confirmation.
