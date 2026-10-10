# V39 Sequence-Prior Ridge Transfer (SPRT) — frozen JUN result — 2026-10-10

**FINAL STATUS: `V39_SPRT_JUN_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen result

| Arm | Macro Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| **V36 SACT** | **0.630900** | 0.151706 | **0.294231** |
| V39 SPRT | 0.626847 | **0.123660** | 0.292308 |
| CCRC | 0.616206 | 0.148602 | 0.215385 |
| ACST | 0.615261 | 0.179934 | 0.213462 |
| Consensus | 0.612701 | 0.186931 | 0.209615 |

20,000-repeat paired held-out-partner bootstrap, seed `20261010`:
- SPRT: mean `0.626847`, 95% CI `[0.562352, 0.691711]`.
- SPRT − SACT: mean `-0.004054`, 95% CI **`[-0.006637, -0.001511]`**.
- SPRT − ACST: mean `+0.011585`, 95% CI `[+0.003065, +0.020960]`.
- SPRT − CCRC: mean `+0.010640`, 95% CI `[+0.004266, +0.017523]`.
- SPRT − consensus: mean `+0.014146`, 95% CI `[+0.005731, +0.022997]`.

SPRT beat SACT on only **20/52** held-out partners. It beat ACST on 31/52, CCRC on 32/52, and consensus on 34/52.

## Selection behavior

All six outer folds selected the same frozen SPRT candidate: `lambda=100`, `beta=4`. Thus sequence information was active in **6/6** folds, but this did not overcome SACT on the primary rank metric.

## Frozen gate decision

- SPRT positive lower CI > 0: **PASS**.
- SPRT − SACT lower CI > 0: **FAIL**.
- SPRT beats SACT on >=31/52 partners: **FAIL (20/52)**.
- sequence prior active in >=4/6 folds: **PASS (6/6)**.
- exact V36 SACT / ACST / CCRC / consensus reproductions: **PASS**.
- RMSE non-inferior to SACT by 0.01: **PASS**, and SPRT is substantially better in magnitude error (`0.123660` vs `0.151706`).
- top-10 overlap non-inferior by 0.01: **PASS** (`0.292308` vs `0.294231`).
- exact 12-calibration / 282-evaluation / zero-overlap geometry: **PASS**.
- source integrity and sequence-distance checks: **PASS**.
- protected original final holdout sealed: **PASS**.

## Interpretation

V39 is a useful **negative architecture checkpoint**. Prior-centered ridge integration materially improves effect-magnitude prediction but significantly lowers the preregistered primary rank metric relative to V36 SACT. Therefore SPRT must not replace SACT as the JUN rank architecture and must not be retuned on this checkpoint.

The result does, however, establish a strong architectural clue: **rank transfer and calibrated effect magnitude appear to prefer different estimators**. A future successor may exploit that distinction, but it must be preregistered independently rather than rescued post hoc.

## Reproducibility

The final GitHub Actions run independently re-downloaded and SHA-256 verified both public JUN sources, passed the five focused V39 tests, reproduced the frozen V39 result, and then passed the complete repository suite: **261 passed, 3 skipped**.

Raw result: `results/v39_sprt_jun_20261010/result.json`.
