# V44 EnvZ SACT complete-case replication — frozen result — 2026-10-10

**FINAL STATUS: `V44_ENVZ_SACT_STRICT_REPLICATION_FAIL`. Novelty claim: NONE. Protected final holdout remained SEALED.**

## Macro metrics

| Arm | Spearman | Centered RMSE | Top-50 overlap |
|---|---:|---:|---:|
| SACT | 0.398195552 | 0.993510574 | 0.266666667 |
| SACT_BETA0 | 0.414220530 | 0.974554267 | 0.260000000 |
| CONSENSUS | 0.393700058 | 1.002029622 | 0.260000000 |

## Frozen uncertainty

- SACT macro 95% CI: [0.323297525, 0.463715221].
- SACT - beta0 95% CI: [-0.022040081, -0.010711492].
- SACT beats beta0 in 0/3 held regulators.

## Gate checks

- SACT_beats_beta0_at_least_2_of_3: FAIL
- SACT_minus_beta0_lower_ci_gt_0: FAIL
- SACT_positive_lower_ci_gt_0: PASS
- exact_1109_evaluation_each_fold: PASS
- exact_1121_complete_case_missense: PASS
- exact_12_calibration_each_fold: PASS
- frozen_sequence_distance_integrity: PASS
- protected_original_final_holdout_sealed: PASS
- source_integrity: PASS

## Decision

preserve V44 negative; retain experimental low-shot calibrated transfer as general core and V36 SACT as JUN-specific specialization

No V36/V37/V38/V39 retuning and no protected-holdout access occurred.
