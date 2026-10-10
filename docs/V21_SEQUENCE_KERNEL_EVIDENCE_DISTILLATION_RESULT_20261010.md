# V21 Sequence-Kernel Evidence Distillation — frozen result — 2026-10-10

**FINAL STATUS: USEFUL SURVIVAL, NOT A STRICT UPGRADE.**

The frozen protocol was committed before any V21 outer score was read. The protected original final holdout remained sealed; PR #5, PR #6, V8, V19 negative confirmation and V20 positive checkpoint remain preserved.

## Result

| Arm | Macro panel Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| V21 SKED | **0.754068** | 0.450431 | **0.743534** |
| V20/plain consensus | 0.753717 | **0.461207** | 0.739224 |
| frozen ProteinMPNN P0 | 0.347837 | 0.254310 | 0.450431 |

20,000-repeat target-stratified bootstrap:

- V21: `0.754068`, 95% CI `[0.739080, 0.768746]`
- V21-P0: `+0.406231`, 95% CI `[+0.382165, +0.431110]`
- V21-consensus: `+0.000352`, 95% CI `[-0.001010, +0.001720]`

V21 beat P0 on 8/8 held-out partners, but beat consensus on only 2/8. Therefore the frozen strict-upgrade criteria failed.

Outer-fold selections:

- fold 0: plain consensus
- fold 1: SKED, k=6, tau=8, beta=0
- fold 2: plain consensus
- fold 3: SKED, k=6, tau=8, beta=0

The ProteinMPNN blend was not selected. Sequence-similarity weighting was useful in two folds but did not produce a statistically reliable overall gain over the already-strong experimental consensus.

Focused tests before scoring: **5 passed**. Full repository tests after scoring: **206 passed, 3 skipped**.

## Decision

Preserve V21 as a positive but non-decisive target-aware transfer checkpoint. Do not retune its sequence-kernel hyperparameters on these outer scores. The next successor should attack the remaining target-specific residual using a genuinely different access mechanism, such as a small held-out-target calibration panel, rather than another similarity-kernel sweep.

Novelty claim: **NONE**. This result is not a same-benchmark comparison against BA-DDG, StaB-ddG, ProteinGuide or other published systems.

Raw result: `results/v21_sked_sh3_20261010/result.json`.