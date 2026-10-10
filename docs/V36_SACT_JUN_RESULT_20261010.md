# V36 Sequence-Anchored Calibrated Transfer (SACT) — frozen JUN result — 2026-10-10

**FINAL STATUS: `V36_SACT_STRICT_UPGRADE_PASS`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen setting
- Exact V24/V25/V31 JUN source geometry: 52 physical bZIP partner contexts and 294 complete canonical JUN single-mutant features.
- Same six deterministic outer folds and same 12 training-only calibration mutations per fold.
- 282 evaluation mutations per held-out partner, disjoint from calibration.
- SACT combines sparse calibration mismatch with normalized partner-sequence Levenshtein distance.
- `(tau,beta)` selected only by leave-one-training-partner-out inner validation from the preregistered grid.

## Primary result
| Arm | Macro Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| **SACT** | **0.630900** | 0.151706 | **0.294231** |
| CCRC | 0.616206 | **0.148602** | 0.215385 |
| LLRC | 0.615936 | 0.150266 | 0.217308 |
| ACST | 0.615261 | 0.179934 | 0.213462 |
| Consensus | 0.612701 | 0.186931 | 0.209615 |

20,000 paired held-out-partner bootstrap, seed `20261010`:
- SACT: mean `0.630900`, 95% CI `[0.566876, 0.695214]`.
- SACT − ACST: mean `+0.015639`, 95% CI **`[+0.008128,+0.023953]`**.
- SACT − CCRC: mean `+0.014694`, 95% CI **`[+0.008980,+0.020868]`**.
- SACT − LLRC: mean `+0.014964`, 95% CI **`[+0.008923,+0.021456]`**.
- SACT − consensus: mean `+0.018199`, 95% CI **`[+0.010928,+0.025942]`**.

SACT beat ACST on **34/52**, CCRC on **38/52**, LLRC on **38/52**, and consensus on **39/52** held-out partners.

## Selection behavior
All six outer folds selected `beta=4.0`, so partner sequence information was used in **6/6 folds**. Five folds selected `tau=10.0`; fold 2 selected `tau=1.0`.

## Frozen gate
Every preregistered promotion criterion passed:
- SACT bootstrap lower bound > 0: PASS.
- SACT − ACST paired lower bound > 0: PASS.
- >=31/52 SACT wins over ACST: PASS (34/52).
- sequence prior selected in >=4/6 folds: PASS (6/6).
- exact ACST/LLRC/CCRC/consensus reproduction: PASS.
- exact 12-calibration / 282-evaluation geometry with zero overlap: PASS.
- sequence-distance/source-integrity checks: PASS.
- protected original final holdout sealed: PASS.

## Interpretation
V36 is a strict JUN development upgrade over the previous experimental-only calibrated transfer family. The additional partner-sequence prior carries transferable information beyond the 12 measured target mutations in this bZIP interaction-context landscape. This is still a development result on a previously used family; it requires independent-family replication before a general claim. Sequence-aware source weighting itself is established methodology, so this result does **not** establish worldwide mathematical novelty.

Raw result: `results/v36_sact_jun_20261010/result.json`.
