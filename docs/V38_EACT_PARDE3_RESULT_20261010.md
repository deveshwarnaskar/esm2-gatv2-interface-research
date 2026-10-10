# V38 ESM2-Anchored Calibrated Transfer on ParE3/ParD3 — result — 2026-10-10

**FINAL STATUS: `V38_EACT_PARDE3_STRICT_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen primary result
| metric | EACT | exact V29 ACST |
|---|---:|---:|
| macro Spearman | **0.437807** | 0.432863 |
| centered RMSE | 0.329427 | 0.321123 |
| top-50 overlap | 0.157222 | 0.152778 |

Paired EACT - ACST Spearman: **+0.004945**.
95% held-out-background bootstrap CI: **[-0.002692, +0.015364]**.
EACT beat ACST on **19/36** backgrounds.
Sequence-aware expert selected on **36/36** backgrounds.

## Frozen gate
- EACT_positive_lower_gt_0: **PASS**
- EACT_minus_ACST_lower_gt_0: **FAIL**
- EACT_beats_ACST_at_least_22_of_36: **FAIL**
- sequence_aware_selected_at_least_18_of_36: **PASS**
- exact_V29_ACST_per_context_reproduction: **PASS**
- exactly_19_calibration_each: **PASS**
- exactly_1912_evaluation_each: **PASS**
- zero_calibration_evaluation_overlap: **PASS**
- source_and_ESM_checkpoint_integrity: **PASS**
- protected_holdout_sealed: **PASS**

## Interpretation
V38 is a formal FAIL under the frozen strict upgrade gate. Preserve the result and do not retune this ParD3 checkpoint.

No post-score retuning was performed. Raw result: `results/v38_eact_pard3_20261010/result.json`.
