# V33 Support-Conditioned Mutation Attention — frozen JUN result — 2026-10-10

**FINAL STATUS: `V33_SCMA_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Frozen study
V33 tested a nonlinear support-conditioned attention model on the exact V24/V25/V31 JUN/bZIP low-shot access regime: 52 partner contexts, 294 complete JUN single-amino-acid mutations, 12 training-selected calibration measurements per held-out partner, and 282 disjoint evaluation mutations.

SCMA encoded the measured calibration residuals as support tokens, used query-specific cross-attention for each unmeasured mutation, and decoded a nonlinear partner-specific residual. The architecture, optimizer, 500 training steps and 3-seed ensemble were frozen before outer scoring. No ACST/LLRC/CCRC fallback was available inside SCMA.

## Result

| Arm | Macro Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| SCMA | 0.599563 | **0.113179** | **0.238462** |
| CCRC / frozen V31 | **0.616206** | 0.148602 | 0.215385 |
| LLRC / frozen V24 | 0.615936 | 0.150266 | 0.217308 |
| ACST / frozen V25 | 0.615261 | 0.179934 | 0.213462 |
| zero-target consensus | 0.612701 | 0.186931 | 0.209615 |

20,000-repeat held-out-partner bootstrap, seed `20261010`:
- SCMA: mean `0.599563`, 95% CI `[0.532930, 0.666424]`.
- SCMA − CCRC: mean `-0.016644`, 95% CI `[-0.024965, -0.008453]`.
- SCMA − LLRC: mean `-0.016374`, 95% CI `[-0.025036, -0.007790]`.
- SCMA − ACST: mean `-0.015699`, 95% CI `[-0.025639, -0.005444]`.
- SCMA − consensus: mean `-0.013138`, 95% CI `[-0.023650, -0.002724]`.

SCMA beat CCRC on 14/52 partners, LLRC on 17/52, ACST on 17/52, and consensus on 20/52.

## Frozen gate decision
- SCMA positive lower CI > 0: **PASS**.
- SCMA − CCRC lower CI > 0: **FAIL**.
- SCMA − LLRC lower CI > 0: **FAIL**.
- SCMA − ACST lower CI > 0: **FAIL**.
- SCMA beats CCRC on >=31/52: **FAIL (14/52)**.
- SCMA beats LLRC on >=31/52: **FAIL (17/52)**.
- SCMA beats ACST on >=31/52: **FAIL (17/52)**.
- exact CCRC/LLRC/ACST/consensus reproductions: **PASS**.
- source/calibration/overlap checks and sealed holdout: **PASS**.

V33 is therefore a formal strict-upgrade **FAIL**. Its architecture, loss weights, seeds, training steps and dimensions must not be retuned on this checkpoint.

## Mechanistic interpretation
The failure is informative rather than merely negative. SCMA substantially reduces centered RMSE and increases top-10 overlap, showing that the sparse support set contains information a nonlinear attention model can exploit for partner-specific effect magnitude and extreme-mutation recovery. However, that model distorts the full 282-mutation ordering enough to reduce Spearman.

This separates two objectives that the earlier linear methods blurred together:
- **global ranking:** still best served by the strong consensus/linear-transfer backbone;
- **partner-specific magnitude/extreme recovery:** SCMA is substantially better in this JUN experiment.

A successor should not simply retune V33. If pursued, it should be a new preregistered architecture that preserves the strong linear rank backbone and uses a nonlinear support-conditioned residual only where training-only evidence predicts genuine partner-specific deviation, or else use an explicitly rank-preserving/listwise objective. Any such successor must be frozen as a new checkpoint before scoring.

Focused V33 tests: **5 passed**. Full repository suite after scoring: **237 passed, 3 skipped**.

Raw result: `results/v33_scma_jun_20261010/result.json`.
