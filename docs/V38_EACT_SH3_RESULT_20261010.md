# V38 ESM-2–Anchored Calibrated Transfer (EACT) — SH3 result — 2026-10-10

**FINAL STATUS: `V38_EACT_SH3_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen result
| Arm | Macro Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| EACT | 0.763871 | 0.509615 | 0.752404 |
| V26 SIMPLE_SELECTOR | 0.766110 | 0.514423 | 0.764423 |
| V23 LLRC | 0.765988 | 0.521635 | 0.764423 |
| Consensus | 0.757650 | 0.475962 | 0.745192 |

Bootstrap:
- EACT: mean `0.763871`, 95% CI `[0.7467525936234818, 0.780672233468286]`.
- EACT − SIMPLE_SELECTOR: `-0.002239`, 95% CI `[-0.007523616734143048, 0.0028677462887989114]`.
- EACT − LLRC: `-0.002117`, 95% CI `[-0.010197579284750334, 0.005739709851551948]`.
- EACT − consensus: `+0.006220`, 95% CI `[-0.0035889001349527737, 0.015865384615384604]`.

Wins: `{'CONSENSUS': 5, 'LLRC': 4, 'SIMPLE_SELECTOR': 2}`. ESM prior selected in `4/4` folds.

## Frozen checks
```json
{
  "EACT_beats_SIMPLE_SELECTOR_at_least_5_of_8": false,
  "EACT_minus_SIMPLE_SELECTOR_lower_above_zero": false,
  "EACT_positive_bootstrap_lower_above_zero": true,
  "ESM2_checkpoint_and_embedding_integrity": true,
  "ESM_beta_selected_in_at_least_3_of_4_folds": true,
  "exact_V26_baseline_reproductions": true,
  "one_19AA_calibration_panel_and_52_eval_sites": true,
  "partner_sequence_hash_integrity": true,
  "protected_holdout_sealed": true,
  "zero_calibration_evaluation_overlap": true
}
```

## Interpretation
V38 prospectively tests whether a frozen ESM-2 8M representation can rescue the partner-sequence prior that failed under raw edit distance in V37. The serialization fix preceding this result changed only conversion of an integrity `numpy.bool_` to a Python `bool`; no scientific computation or frozen choice changed. The exact preregistered gate is preserved without retuning. Worldwide mathematical novelty remains unclaimed.

Raw result: `results/v38_eact_sh3_20261010/result.json`.
