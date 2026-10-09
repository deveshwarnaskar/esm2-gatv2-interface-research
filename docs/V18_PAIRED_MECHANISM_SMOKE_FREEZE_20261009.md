# V18 odd swap-set residual — paired mechanism smoke freeze — 2026-10-09

**Status: FROZEN BEFORE OUTCOMES. Novelty claim: NONE. This is a train-derived engineering/mechanism screen only. Original validation/final holdout and V8 confirmation remain SEALED.**

V17 was rejected algebraically because linear averaging of all pairwise swap contrasts collapses exactly to a scaled diagonal-minus-grand-mean registration statistic. V18 changes only that collapsed step: each vector swap contrast is passed through a shared bias-free linear map and odd `tanh` before pooling. The matched `linear_control` has identical trainable tensors and omits only the pre-pooling nonlinearity.

## Frozen data boundary

Reuse only `results/v14_nested_smoke_manifest_20261008/manifest.json`, SHA256 `cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13`, containing 234 train and 58 smoke-development records derived exclusively from the diagnosis training partition. Parent validation/test and the original final holdout are excluded.

## Frozen model and optimization

Both arms use official frozen ESM-2 8M, layer 3, CA interface cutoff 8 A, mask fraction 0.15, mask seed 49317, AdamW lr 0.001, weight decay 0.01, batch 4, gradient clip 1.0, seed 18, exactly one CPU epoch. `hidden_dim=64`, `contrast_dim=64`.

Arms are parameter-identical and identically initialized:

- `linear_control`: ordinary GATv2 base path plus the linear pooled swap-contrast branch (the V17-collapsed control).
- `v18`: the same tensors, but applies `tanh` independently to every encoded pairwise swap token before mean pooling.

The runner must abort if trainable parameter counts or state-dict keys differ.

## Frozen paired training objective

For each training example compute masked cross-entropy on the observed registration (`CE_actual`) and on the deterministic within-receiver one-step target-source rotation (`CE_roll`). Both arms use exactly:

`L = CE_actual + softplus(CE_actual - CE_roll)`.

No margin or tunable contrastive coefficient is introduced.

## Frozen evaluation

For frozen ESM and both trained arms record actual family-macro NLL, residue-micro metrics, rolled-registration family-macro NLL, paired actual-vs-roll difference, registration utility `U = NLL_roll - NLL_actual`, final base/swap gates, parameter counts, and paired difference versus frozen ESM.

## Predeclared decision

Escalate V18 only if **all** are true:

1. `V18 actual family-macro NLL - linear-control actual family-macro NLL <= +0.02`;
2. `V18 registration utility > 0`;
3. `V18 registration utility - linear-control registration utility >= +0.005`.

If any condition fails, preserve the result and do not tune the seed, width, nonlinearity, mask pattern, objective, roll transform, epoch count, learning rate or thresholds after seeing the outcome.

Passing this one-seed screen would authorize only a separately frozen multi-seed development comparison. It would not establish historical novelty, affinity improvement, docking accuracy, de novo design success, or unseen-family generalization.
