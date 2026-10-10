# V34 Backbone-Preserving Support Attention Residual — frozen JUN result — 2026-10-10

**FINAL STATUS: `V34_BPSAR_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Result

| Arm | Macro Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| BPSAR | 0.594065 | **0.129515** | **0.219231** |
| CCRC / frozen V31 | **0.616206** | 0.148602 | 0.215385 |
| LLRC / frozen V24 | 0.615936 | 0.150266 | 0.217308 |
| ACST / frozen V25 | 0.615261 | 0.179934 | 0.213462 |
| zero-target consensus | 0.612701 | 0.186931 | 0.209615 |

20,000-repeat paired bootstrap:
- BPSAR: mean `0.594065`, 95% CI `[0.526426, 0.662017]`.
- BPSAR − CCRC: mean `-0.022142`, 95% CI **`[-0.030152, -0.013949]`**.
- BPSAR − LLRC: mean `-0.021872`, 95% CI `[-0.030387, -0.013253]`.
- BPSAR − ACST: mean `-0.021196`, 95% CI `[-0.030020, -0.012320]`.
- BPSAR − consensus: mean `-0.018636`, 95% CI `[-0.028184, -0.008966]`.

BPSAR beat CCRC on only **15/52** held-out partners.

## Frozen gate
- BPSAR positive lower CI > 0: **PASS**.
- BPSAR − CCRC lower CI > 0: **FAIL**.
- BPSAR beats CCRC on >=31/52: **FAIL (15/52)**.
- exact CCRC/LLRC/ACST/consensus reproductions: **PASS**.
- centered-RMSE non-inferiority: **PASS**.
- top-10 non-inferiority: **PASS**.
- calibration/source/overlap/holdout integrity checks: **PASS**.

Therefore V34 is a formal strict-upgrade **FAIL** and must not be retuned.

## Interpretation
BPSAR began exactly at the frozen CCRC backbone through a zero-initialized correction head and trained its correction with an explicit final-landscape pairwise ranking objective. Despite that safeguard, learned nonlinear corrections significantly worsened held-partner Spearman. As in V33, they improved magnitude-related error and top-extreme recovery.

The repeated pattern is now strong evidence against continuing to add nonlinear corrections on the JUN checkpoint: the partner-specific component can improve magnitude/extreme identification, but the shared cross-partner landscape dominates full ordering and neural corrections overfit that weaker component. The next high-value work should therefore move away from further neural rank tuning and toward either (a) information-efficient calibration selection / experimental design, or (b) a broader synthesis of where calibrated transfer works versus fails across SH3, JUN, KRAS, ParE3/ParD3 and Hsp90.

Focused V34 tests: **5 passed**. Full repository suite after scoring: **242 passed, 3 skipped**.

Raw result: `results/v34_bpsar_jun_20261010/result.json`.
