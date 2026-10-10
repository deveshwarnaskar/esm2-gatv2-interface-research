# Source-only calibration-design challenge — result

**Formal status: CALIBRATION_DESIGN_DEVELOPMENT_UPGRADE_FAIL. Operator novelty: NONE. Protected final holdout: SEALED.**

Own branch: `research/independent-rank-transfer-challenge-20261010`. Frozen design commit `f9aa2b80daf7f057b22e6df5cddca9203389c0d5` was pushed and remotely verified before scoring. The verification record itself was then committed at `05983c83cdbcd0932510fc02a9d57f9bb4837f50`. Exact source hashes, unchanged query geometry, 19-label support disjointness and the frozen implementation all reproduced before scoring. No threshold, candidate, budget, query cohort or comparator was changed after results were seen.

This is a bounded development experiment on the already-studied benign Myo3 SH3 family, not fresh blinded confirmation and not a de-novo binder experiment. The original protected project holdout remained sealed.

## Primary conclusion

The prospectively frozen D-optimal support redesign **fails** the strict development-upgrade gate. It is slightly worse than the original fixed 19-measurement support and does not beat the prior rank-based SH3 challenger. Therefore the measurement-design hypothesis is rejected as the primary upgrade; the diagnostic spread support cannot rescue it. No post-score tuning or V50-style rescue search is justified by this result.

## Frozen SH3 results

| Arm | Spearman | Top1 | Top3 |
|---|---:|---:|---:|
| FIXED_RAW_BETA0 | 0.770512821 | 0.526442308 | 0.774038462 |
| DOPT_RAW_BETA0 | 0.767139001 | 0.519230769 | 0.764423077 |
| SPREAD_RAW_BETA0 | 0.765751518 | 0.512019231 | 0.766826923 |
| RANK_BOTH_PRIOR | 0.774384278 | 0.531250000 | 0.771634615 |
| SIMPLE_SELECTOR_PRIOR | 0.766109987 | 0.514423077 | 0.764423077 |
| CONSENSUS_PRIOR | 0.757650135 | 0.475961538 | 0.745192308 |

| DOPT minus comparator | Mean Spearman difference | 95% paired partner CI | Partner wins |
|---|---:|---|---:|
| FIXED_RAW_BETA0 | -0.003373819 | [-0.006182524, -0.000278340] | 2/8 |
| RANK_BOTH_PRIOR | -0.007245277 | [-0.017219130, +0.001893556] | 2/8 |
| SIMPLE_SELECTOR_PRIOR | +0.001029015 | [-0.005170378, +0.007051282] | 4/8 |
| CONSENSUS_PRIOR | +0.009488866 | [-0.002142375, +0.020415823] | 6/8 |

## Frozen gate

| Requirement | Outcome |
|---|---|
| DOPT absolute Spearman lower CI > 0 | PASS |
| DOPT−FIXED mean gain >= 0.005 | FAIL |
| DOPT−FIXED paired lower CI > 0 | FAIL |
| DOPT beats FIXED on >=5/8 partners | FAIL |
| DOPT−RANK_BOTH prior paired lower CI > 0 | FAIL |
| DOPT beats RANK_BOTH prior on >=5/8 partners | FAIL |
| Top1 no more than 0.02 below FIXED | PASS |
| Fixed baseline exact reproduction | PASS |
| Fixed inner tau exact reproduction | PASS |
| Same 52-query / 19-support disjoint geometry | PASS |

## Interpretation

The primary D-optimal arm scores 0.767139 versus 0.770513 for the fixed support, a paired difference of -0.003374 with 95% CI [-0.006183, -0.000278]. This is evidence against the prespecified claim that standard source-only D-optimal selection improves the frozen 19-measurement SH3 calibration budget in this development setting.

The result does **not** invalidate the already-packaged SACT research implementation; it rejects this additional acquisition-design upgrade. The portable SACT package remains an engineering baseline with its previously documented scientific limits: operator novelty is not established, JUN provides the strongest sequence-specific retrospective positive, and independent generalization/direct binder validation remain unresolved.

## Verification

Focused tests: **12 passed**. Full non-pretrained repository suite: **307 passed, 2 skipped, 1 deselected**. All frozen files unchanged after scoring: **True**. Maximum baseline reproduction error: **0.0**. Exact source hashes and admission record reproduced before scoring. Protected final holdout: **SEALED**.

Complete per-partner scores, supports, inner selections, source weights, bootstrap distributions and access records are preserved in `results/calibration_design_20261010/result.json`.
