# V34 Backbone-Preserving Support Attention Residual (BPSAR) — frozen JUN protocol — 2026-10-10

**STATUS: FROZEN BEFORE OUTER SCORING. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Motivation
V33 SCMA improved centered RMSE and top-10 recovery but significantly degraded full-landscape Spearman. V34 therefore does not replace the strong linear rank model. It freezes V31 CCRC as an explicit backbone and allows support-conditioned attention to learn only a nonlinear correction. The correction head is initialized to zero, so optimization starts exactly at the CCRC prediction.

## Frozen data/access
- Exact V24/V25/V31/V33 JUN sources and SHA-256 checks.
- 52 bZIP partner contexts and 294 complete canonical JUN single-mutant features.
- Same six deterministic outer folds (`target_index % 6`).
- Same training-only top-variance 12 calibration mutations per outer fold.
- 12 held-out-partner measurements; 282 disjoint evaluation mutations.
- Protected original final holdout remains sealed.

## Frozen CCRC backbone
Use the already-frozen V31 CCRC choice for each outer fold, read from the V31 result file. No CCRC hyperparameter is reselected in V34.

For training-task construction, each outer-training partner is treated as a pseudo-held task: its CCRC baseline is computed from the other outer-training partners only, using the outer fold's fixed 12 calibration mutation identities and the locked V31 `(lambda, gamma)` choice. Thus neural correction targets are based on leave-one-training-partner-out baseline predictions.

## BPSAR architecture
- mutation-ID embedding: 12 dimensions
- support token: `[mutation embedding, normalized calibration residual]`
- support hidden layer: 32 tanh units
- query/key/value attention dimension: 16
- query-specific cross-attention over the 12 support measurements
- decoder hidden layer: 32 tanh units
- scalar normalized correction output
- final decoder layer weight and bias initialized to exactly zero
- final prediction: `CCRC_backbone + mutation_scale * neural_correction`

No ACST/LLRC/SCMA fallback or mixture selector is permitted.

## Frozen normalization
For each outer fold, mutation scales are estimated only from outer-training residuals around the outer-training consensus:
`scale_j = max(std_j, 0.1 * median_positive_std, 1e-6)`.
Support residuals and neural correction targets are expressed in these fixed outer-training scales.

## Frozen rank-aware training
- optimizer: AdamW
- learning rate: `0.003`
- weight decay: `0.001`
- steps per ensemble member: `400`
- gradient clipping norm: `5.0`
- ensemble: 3 deterministic seeds `20261010 + 100*fold + {0,1,2}`
- deterministic rank pair count: `4096` query-mutation pairs per outer fold, sampled once from the 282 query indices using seed `20261010 + fold`
- rank temperature: median outer-training standard deviation of raw fitness over the 282 query mutations, floored at `1e-3`

Loss on outer-training pseudo-held tasks:
`0.25 * normalized_correction_MSE + 1.0 * pairwise_logistic_rank_loss(final_raw_prediction) + 0.10 * (1 - Pearson(final_raw_prediction, raw_target)) + 0.01 * mean(correction^2)`.

The pairwise term operates on the **final raw prediction after adding the CCRC backbone**, not on the neural residual alone.

## Frozen matched baselines
Reproduce exactly:
- CCRC / V31 macro Spearman `0.6162063530994293`;
- LLRC / V24 `0.6159364592971084`;
- ACST / V25 `0.6152611201673314`;
- consensus `0.6127009801504468`.

## Primary metric
Macro held-out-partner Spearman over the same 282 unmeasured mutations.

## Frozen strict promotion gate
V34 is promoted only if all are true:
1. BPSAR positive 95% bootstrap lower bound > 0.
2. BPSAR − CCRC paired bootstrap lower bound > 0.
3. BPSAR beats CCRC on at least 31/52 held-out partners.
4. Exact CCRC/LLRC/ACST/consensus reproductions.
5. BPSAR centered RMSE is no worse than CCRC by more than `0.01` absolute.
6. BPSAR top-10 overlap is no worse than CCRC by more than `0.01` absolute.
7. Exactly 12 calibration mutations, zero calibration/evaluation overlap, source integrity checks pass.
8. Protected original final holdout remains sealed.

If any criterion fails, preserve V34 without retuning this checkpoint.

## Interpretation boundary
Attention, residual correction, pairwise ranking losses and pretrained/frozen backbones are established ideas. A PASS would establish a stronger low-shot interaction-context architecture under this frozen benchmark, not worldwide mathematical novelty. Novelty would still require exact prior-art comparison of the full biological access regime and architecture combination.
