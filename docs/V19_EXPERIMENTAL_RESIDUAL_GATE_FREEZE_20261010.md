# V19 experimental-residual target-switch development gate — freeze — 2026-10-10

**Status: FROZEN BEFORE OUTCOME MODEL FIT. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

## Question

Does the V19 successor contain a learnable **partner-specific experimental prediction-error signal** beyond a mutation-specific calibration term, when the held-out partner has never contributed assay outcomes to fitting?

This is a mechanism-development gate inside the bZIP family, not publication-grade family generalization.

## Source and cohort

Use GEO GSE306110 `TableS1_all_unfiltered_data.txt.gz`, locally pinned SHA256:

`fc83694a9197a92f4335dce4819d866346d726dbffbc5cdf27693a26a44ac9c2`.

Apply the source repository's published QC rules before our model logic: `i1,i2,i3 > 10`, `o1,o2,o3 > 0`, `expected_bait == TRUE`, and exclude `ATF7` bait. Then retain canonical single-AA substitutions with finite measured `dLFC`, finite `ind_model_pred`, and a finite same-bait/same-partner WT `ind_model_pred`.

For clean vectorized leave-one-partner-out evaluation, retain only mutation identities `(wt_bait, position, wt_aa, mut_aa)` having all 54 partner contexts after these rules. This completeness rule uses presence/finite-value status only, not effect size or model accuracy.

## Frozen baseline effect

The source individual thermodynamic model is the frozen target-aware baseline because it is the stronger, partner-conditioned source model. For mutation `g` against partner `T`:

`D_base(g,T) = ind_model_pred(mutant,g,T) - ind_model_pred(WT,bait,T)`.

Measured target:

`D_exp(g,T) = dLFC(g,T)`.

Residual:

`E(g,T) = D_exp(g,T) - D_base(g,T)`.

## Frozen target representation

Use frozen ESM-2 8M (`esm2_t6_8M_UR50D`, layer 6) mean-pooled partner-sequence embeddings. No assay outcome is used to form these embeddings.

Inside every leave-one-partner-out fold, fit PCA/SVD on the 53 training-partner embeddings only and keep exactly **8** components. Project the held-out partner using the training mean/components. No component-count tuning is allowed.

## Frozen arms

For every mutation independently but evaluated jointly across thousands of mutations:

- **A baseline:** `D_base` only.
- **B target-independent calibration control:** `D_base + mean_train(E_g)`; this can repair a generic mutation-specific bias but cannot depend on target identity.
- **C V19 experimental-residual target term:** fit centered residuals on the 8-D training-partner ESM coordinates with fixed ridge `lambda=1.0`, then predict the held-out partner residual. This is the development analogue of the target-centered `R_m-R_w` energy correction.
- **D target-shuffled control:** identical to C, but deterministically permute the mapping between training-partner embeddings and residual columns using seed `20261010` independently per fold. No outcome-guided permutation selection.

All linear algebra is closed-form; there is no hyperparameter search, early stopping, or fold-specific tuning.

## Split and primary metric

Use **leave-one-partner-out** over all 54 bZIP partners. Each held-out partner is a primary bootstrap unit.

Primary metric: RMSE of measured mutation effect `dLFC`, computed within held-out partner and macro-averaged equally across the 54 partners. Lower is better.

Also report partner-macro MAE and Spearman correlation descriptively.

Use a deterministic 20,000-resample partner bootstrap (seed `20261010`) for `C-B` RMSE.

## Frozen advancement rule

Advance the V19 experimental-residual mechanism only if all are true:

1. C has lower partner-macro RMSE than B;
2. relative macro-RMSE reduction `(B-C)/B` is at least **1%**;
3. 95% bootstrap upper bound for partner-level `C-B` RMSE is below zero;
4. C beats B in at least **60%** of the 54 held-out partners;
5. the shuffled-control improvement over B is less than half of C's improvement over B.

Failure preserves V19 as an interesting mathematical construction but rejects this experimental-residual realization. Do not tune PCA dimension, ridge strength, QC, completeness, representation, metric, or thresholds after seeing results and call it the same gate.

## Protected data

Do not open V8 confirmation, original project validation, or final holdout for this gate. Do not use the already-inspected bZIP54 synthetic-design table for model selection.
