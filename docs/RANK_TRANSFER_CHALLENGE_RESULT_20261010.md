# Frozen rank-transfer performance challenge — result

**Formal status: RANK_TRANSFER_DEVELOPMENT_UPGRADE_FAIL. Operator novelty: NONE. Protected final holdout: SEALED.**

Own branch: `research/independent-rank-transfer-challenge-20261010`. Freeze `f901c30ba4c7609402750e72e1f3dbf95f6d5dd4` was pushed and all 18 dependency blobs and seven additions were verified against GitHub before scoring. No frozen source, candidate, metric or threshold changed afterward.

This is a new frozen calculation on previously studied JUN and SH3 development data, not fresh blinded confirmation. Source-identical original SH3 metadata recovery remains blocked; this uses the already-independent canonical sequence pin. Existing failed checkpoints and all concurrent branches remain unchanged.

## Primary conclusion

RANK_BOTH fails the JUN gain, positive paired-CI, 31/52-win and top10 guardrail requirements. It passes the prespecified SH3 noninferiority/protection requirement. Its SH3 mean improves numerically, but superiority to the strongest matched raw/no-sequence control is not established. Overall upgrade FAIL. Do not cherry-pick a diagnostic arm or weaken the gate.

## JUN — all arms

| Arm | spearman | top10_overlap | rank_rmse |
|---|---:|---:|---:|
| SACT_RAW | 0.630900308 | 0.294230769 | 0.229834794 |
| MATCHED_NO_SEQUENCE | 0.612806669 | 0.213461538 | 0.239359418 |
| RANK_DISTANCE | 0.630358622 | 0.311538462 | 0.228542943 |
| RANK_AGGREGATION | 0.626191519 | 0.213461538 | 0.231893130 |
| RANK_BOTH | 0.628815341 | 0.232692308 | 0.230062774 |
| RANK_BOTH_NO_SEQUENCE | 0.614536448 | 0.203846154 | 0.238935769 |
| BORDA_CONSENSUS | 0.610483797 | 0.194230769 | 0.241674295 |
| CONSENSUS | 0.612700980 | 0.209615385 | 0.239773341 |
| SIMPLE_SELECTOR | 0.615261120 | 0.213461538 | 0.237535876 |

| RANK_BOTH minus comparator | Mean Spearman difference | 95% paired partner CI | Partner wins |
|---|---:|---|---:|
| SACT_RAW | -0.002084966 | [-0.005585842, +0.001312217] | 24/52 |
| MATCHED_NO_SEQUENCE | +0.016008673 | [+0.009490114, +0.022454010] | 39/52 |
| RANK_DISTANCE | -0.001543280 | [-0.006177740, +0.003452447] | 21/52 |
| RANK_AGGREGATION | +0.002623823 | [-0.000409140, +0.005591039] | 34/52 |
| RANK_BOTH_NO_SEQUENCE | +0.014278893 | [+0.007999844, +0.020804995] | 38/52 |
| BORDA_CONSENSUS | +0.018331544 | [+0.010834685, +0.026181624] | 36/52 |
| CONSENSUS | +0.016114361 | [+0.008843839, +0.023675088] | 35/52 |
| SIMPLE_SELECTOR | +0.013554221 | [+0.006631705, +0.021040438] | 35/52 |

| Frozen requirement | Outcome |
|---|---|
| gain_at_least_0_005_over_SACT | FAIL |
| positive_paired_lower_over_SACT | FAIL |
| at_least_31_of_52_SACT_wins | FAIL |
| top10_no_more_than_0_02_loss | FAIL |
| positive_absolute_lower | PASS |
| baseline_reproduction | PASS |
| measured_disjoint_access | PASS |

## SH3 — all arms

| Arm | spearman | top1 | top3 |
|---|---:|---:|---:|
| SACT_RAW | 0.769551282 | 0.536057692 | 0.774038462 |
| MATCHED_NO_SEQUENCE | 0.770512821 | 0.526442308 | 0.774038462 |
| RANK_DISTANCE | 0.772246120 | 0.543269231 | 0.764423077 |
| RANK_AGGREGATION | 0.772570850 | 0.516826923 | 0.759615385 |
| RANK_BOTH | 0.774384278 | 0.531250000 | 0.771634615 |
| RANK_BOTH_NO_SEQUENCE | 0.773313090 | 0.526442308 | 0.762019231 |
| BORDA_CONSENSUS | 0.768986821 | 0.502403846 | 0.759615385 |
| CONSENSUS | 0.757650135 | 0.475961538 | 0.745192308 |
| SIMPLE_SELECTOR | 0.766109987 | 0.514423077 | 0.764423077 |

| RANK_BOTH minus comparator | Mean Spearman difference | 95% paired partner CI | Partner wins |
|---|---:|---|---:|
| SACT_RAW | +0.004832996 | [-0.001627868, +0.011994033] | 5/8 |
| MATCHED_NO_SEQUENCE | +0.003871457 | [-0.003900978, +0.012476067] | 5/8 |
| RANK_DISTANCE | +0.002138158 | [-0.004048794, +0.008101383] | 5/8 |
| RANK_AGGREGATION | +0.001813428 | [-0.003690115, +0.007856781] | 3/8 |
| RANK_BOTH_NO_SEQUENCE | +0.001071188 | [-0.000965756, +0.003120783] | 4/8 |
| BORDA_CONSENSUS | +0.005397457 | [-0.001147381, +0.011868715] | 4/8 |
| CONSENSUS | +0.016734143 | [+0.006853070, +0.026982224] | 7/8 |
| SIMPLE_SELECTOR | +0.008274291 | [-0.001417109, +0.017725413] | 5/8 |

| Frozen requirement | Outcome |
|---|---|
| noninferiority_lower_above_minus_0_01_vs_strong_raw_control | PASS |
| top1_no_more_than_0_02_loss | PASS |
| positive_absolute_lower | PASS |
| baseline_reproduction | PASS |
| measured_disjoint_access | PASS |

## Interpretation and provenance

JUN compares whole-query-landscape ranks; SH3 compares within-position 19-AA ranks. Their absolute values are not the same task. Complete per-partner values, inner candidate scores/selections, actual support/query identities and every metric CI are in the result JSON. The primary 20,000-resample uncertainty unit is the partner, with seed 20261010.

Rank utilities are dimensionless. Percentile-rank RMSE is not native assay-score RMSE, Kd or ddG. No 20-AA physical design or prospective binder experiment was performed. Weighted Borda/rank aggregation, ordinal prediction and rank integration of MAVEs already exist (RankAggreg 2009, FSFP 2024 and ESMRank 2026); the operator novelty hypothesis was rejected before scoring. MAVE-NN motivates auditing measurement scales but does not show that scale distortion causes these failures.

Sources remain Bendel JUN DOI 10.1038/s41467-024-53195-4 / GSE245326 and Myo3 SH3 DOI 10.1038/s41467-025-56597-0 / PRJNA1079703. Exact workbook/table/DMS/cohort/sequence fingerprints are in data_admission.json and inherited manifests.

## Verification

Focused: 19 passed. Full repository suite: 295 passed, 3 existing opt-in skips. Frozen files unchanged: True. Maximum baseline reproduction error: 1.1102230246251565e-16. No old V19 confirmation, protected data, ESM embedding, MPNN or structure prediction was run.

## Next bounded question

A separate, prospectively frozen SH3 calibration-design challenge may ask whether spreading the SAME 19 target measurements over the SAME six already-excluded anchor sites improves information about sibling preference. That would test experimental access efficiency with standard optimal design, not mathematical novelty. It must keep all 52 query positions unchanged and preserve this failed rank-transfer result.
