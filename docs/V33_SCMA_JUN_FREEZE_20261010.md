# V33 Support-Conditioned Mutation Attention (SCMA) — frozen JUN protocol — 2026-10-10

**STATUS: FROZEN BEFORE OUTER SCORING. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
V25/V31 show that ACST, LLRC and linear covariance completion extract nearly the same JUN rank signal. V33 tests a genuinely different model class: a support-conditioned neural process that uses the 12 measured mutations of a new partner as a query-specific attention memory and nonlinearly predicts the remaining mutation residuals.

## Frozen data and folds
- Reuse the exact V24/V25/V31 JUN sources and SHA-256 checks.
- 52 physical bZIP partner contexts.
- 294 complete canonical JUN single-amino-acid mutations.
- Same deterministic six outer folds (`target_index % 6`).
- Same training-only top-variance 12 calibration mutations as V24/V25/V31.
- Exactly 12 held-out-partner measurements; 282 disjoint evaluation mutations.
- Protected original final holdout remains sealed.

## Model: SCMA
For each outer fold:
1. Compute the outer-training consensus `mu_j` for every mutation and residual scale `s_j = max(std_j, 0.1 * median(std), 1e-6)` using outer-training partners only.
2. Use a learned mutation-ID embedding `E_j` of dimension 12. Mutation IDs are shared across partner contexts within the same JUN landscape.
3. For each training partner, form leave-one-training-partner-out residuals relative to the consensus of the other training partners. The fixed outer-fold calibration mutation indices are used as the support set.
4. Each support token is `[E_anchor, normalized measured residual]` and is encoded by a two-layer tanh MLP.
5. For every query mutation, a learned query projection of `E_query` cross-attends over the 12 support tokens. Attention is query-specific, so different unmeasured mutations may use different calibration evidence.
6. A nonlinear decoder maps `[E_query, attended support context]` to the normalized query residual.
7. Prediction on a held-out partner is `mu_j + s_j * residual_hat_j`.

This architecture does not choose or weight sibling partners directly and does not use a linear covariance map. No ACST/LLRC/CCRC fallback is allowed inside SCMA.

## Frozen architecture / optimization
- mutation embedding dimension: 12
- support hidden dimension: 32
- attention key/value dimension: 16
- decoder hidden dimension: 32
- optimizer: AdamW
- learning rate: `0.005`
- weight decay: `0.001`
- full-batch training over all outer-training partner tasks
- optimization steps per seed: `500`
- gradient-norm clipping: `5.0`
- loss: normalized-residual MSE + `0.20 * (1 - mean within-task Pearson correlation)` over the 282 non-calibration mutations
- frozen ensemble seeds per outer fold: `20261010 + 100*fold + {0,1,2}`
- held-partner prediction is the arithmetic mean of the three seed predictions
- no early stopping and no outer-score-driven hyperparameter selection

## Frozen matched baselines
Reproduce on the identical 12-calibration / 282-evaluation access regime:
- V25 ACST / SIMPLE_SELECTOR, expected macro Spearman `0.6152611201673314`;
- V24 LLRC, expected macro Spearman `0.6159364592971084`;
- V31 CCRC, expected macro Spearman `0.6162063530994293`;
- zero-target consensus, expected macro Spearman `0.6127009801504468`.

## Primary metric
Macro held-out-partner Spearman over the 282 unmeasured mutations.

## Frozen strict success gate
SCMA is promoted only if every criterion passes:
1. SCMA bootstrap lower 95% bound > 0.
2. SCMA − CCRC paired bootstrap lower 95% bound > 0.
3. SCMA − ACST paired bootstrap lower 95% bound > 0.
4. SCMA − LLRC paired bootstrap lower 95% bound > 0.
5. SCMA beats CCRC on at least 31/52 held-out partners.
6. SCMA beats ACST on at least 31/52 held-out partners.
7. SCMA beats LLRC on at least 31/52 held-out partners.
8. Exact ACST/LLRC/CCRC/consensus macro reproductions.
9. Exactly 12 calibration mutations per target, zero calibration/evaluation overlap, source integrity checks pass.
10. Protected original final holdout remains sealed.

If any criterion fails, preserve V33 without retuning this checkpoint.

## Interpretation boundary
Support-conditioned attention / conditional neural-process ideas are established machine-learning concepts. Even a V33 PASS would not establish worldwide mathematical novelty. A PASS would establish that nonlinear query-specific use of sparse calibration measurements materially outperforms the strong linear/calibration baselines in this protein interaction-context regime. Exact biological-method novelty would still require a dedicated prior-art comparison.
