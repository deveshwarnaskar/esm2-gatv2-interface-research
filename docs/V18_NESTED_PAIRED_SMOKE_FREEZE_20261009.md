# V18 odd swap-set residual — nested paired smoke freeze — 2026-10-09

**Status: FROZEN BEFORE OUTCOMES. Novelty claim: NONE. Engineering/mechanism screen only. Original validation/final holdout and V8 confirmation are NOT IN INPUT.**

## Data boundary

Reuse only the already frozen train-derived V14 nested manifest:

- parent diagnosis manifest SHA256: `446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`;
- nested manifest SHA256: `cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13`;
- train records: `234`;
- smoke-development records: `58`;
- parent validation records used: `0`;
- parent test/final-holdout records used: `0`.

This is historical train reuse, not independent confirmation.

## Frozen model and optimization

Both trainable arms use official frozen ESM-2 8M, adapter insertion after layer 3, CA interface graph cutoff 8 A, mask fraction 0.15, mask seed 49317, AdamW learning rate 0.001, weight decay 0.01, batch size 4, gradient clip 1.0, seed 18, exactly one CPU epoch.

Both arms use `OddSwapSetInterfaceAdapter(dim=320, edge_dim=16, hidden_dim=64, contrast_dim=64)` and therefore have exactly **108,610 trainable parameters**.

- `linear_control`: identical parameters, but contrast tokens are linearly encoded then mean-pooled. Its second branch therefore remains a learned linear transform of the V17/V12-style collapsed statistic.
- `v18`: applies `tanh` to each bias-free encoded swap token **before** mean pooling, preserving pair-resolved nonlinear information.

The two arms must have identical state-dict parameter names and counts. Both start from the same seed.

## Frozen paired objective

For every training sample, evaluate both the observed registration and the deterministic within-receiver one-step target-source rotation. Receiver identities, target-source multisets, geometry slots, labels, masks and model weights are unchanged by the rotation.

Train both arms with the same predeclared objective:

`L = CE_actual + softplus(CE_actual - CE_roll)`.

This mechanism-aligned objective is used from the start because earlier V14 work showed that reconstruction-only training can leave a registration branch unused. It is not introduced after seeing any V18 outcome.

## Readouts

Report frozen ESM reference plus both trainable arms:

1. actual family-macro canonical-20 NLL;
2. rolled-registration family-macro NLL;
3. registration utility `U = NLL_roll - NLL_actual`;
4. paired family-level difference versus frozen ESM;
5. actual-versus-rolled paired bootstrap summary;
6. train actual/rolled NLL and paired objective;
7. base and swap gates;
8. trainable parameter counts;
9. structurally zero-gradient sample/mask counts if any.

## Predeclared escalation rule

V18 advances to architecture freeze / multi-seed validation only if all three conditions hold:

1. `V18 actual family-macro NLL - linear-control actual family-macro NLL <= +0.02`;
2. `V18 registration utility > 0`;
3. `V18 registration utility - linear-control registration utility >= +0.0005`.

The `0.0005` engineering threshold is frozen before outcomes to exclude tiny numerical/noise-scale differences such as those seen in prior failed registration screens. It is not a publication effect-size claim.

If any condition fails, preserve the result and do not change seed, epoch count, widths, activation, masks, roll transform, objective or thresholds after outcome observation.

A pass would justify freezing V18 as the project's architecture candidate for larger validation. It would **not** prove historical novelty, binding affinity improvement, de novo design quality, or physical correctness.
