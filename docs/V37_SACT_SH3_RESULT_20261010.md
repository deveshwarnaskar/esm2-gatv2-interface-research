# V37 SACT SH3 independent sequence-diversity stress test — result — 2026-10-10

**FINAL STATUS: `V37_SACT_SH3_STRICT_REPLICATION_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen result
| Arm | Macro Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| SACT-SH3 | 0.758747 | 0.483173 | 0.754808 |
| V26 SIMPLE_SELECTOR | 0.766110 | 0.514423 | 0.764423 |
| V23 LLRC | 0.765988 | 0.521635 | 0.764423 |
| Consensus | 0.757650 | 0.475962 | 0.745192 |

20,000 held-out-partner bootstrap:
- SACT-SH3: `0.758747`, 95% CI `[0.7415651357962213, 0.7756368083670715]`.
- SACT-SH3 − SIMPLE_SELECTOR: `-0.007363`, 95% CI `[-0.011677631578947373, -0.0031207827260458904]`.
- SACT-SH3 − LLRC: `-0.007241`, 95% CI `[-0.014777433367071522, -5.4824561403512324e-05]`.
- SACT-SH3 − consensus: `+0.001096`, 95% CI `[-0.007890625000000004, 0.010007801956815093]`.

SACT-SH3 wins: `{'CONSENSUS': 5, 'LLRC': 3, 'SIMPLE_SELECTOR': 3}`. Sequence beta was selected in `2/4` folds.

## Frozen checks
```json
{
  "SACT_SH3_beats_SIMPLE_SELECTOR_at_least_5_of_8": false,
  "SACT_SH3_minus_SIMPLE_SELECTOR_lower_above_zero": false,
  "SACT_SH3_positive_bootstrap_lower_above_zero": true,
  "exact_V26_baseline_reproductions": true,
  "one_19AA_calibration_panel_and_52_eval_sites": true,
  "partner_sequence_hash_and_integrity": true,
  "protected_holdout_sealed": true,
  "sequence_beta_selected_in_at_least_3_of_4_folds": false,
  "zero_calibration_evaluation_overlap": true
}
```

## Interpretation
This is a prospective independent-family stress test of the V36 sequence-anchored mechanism under much higher partner-sequence diversity. The preregistered pass/fail decision above is preserved exactly; no sequence representation, distance, grid, calibration rule, split, metric or threshold was retuned after scoring. A failure limits V36 to settings where partner sequence similarity is informative; a pass supports broader generalization. Worldwide mathematical novelty remains unclaimed.

Raw result: `results/v37_sact_sh3_20261010/result.json`.
