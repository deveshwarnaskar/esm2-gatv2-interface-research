# V28 KRAS Table 5 high-confidence ACST corrected replication — result — 2026-10-10

**FINAL STATUS: `V28_KRAS_TABLE5_ACST_REPLICATION_FAIL` under the frozen strict superiority gate. Novelty claim: NONE. Protected original final holdout remained sealed.**

## Integrity / cohort
- Source: Weng et al. Supplementary Table 5, SHA256 `a517f2493f5edf5a70e2f6cfd948461f17a7bf8f1c0d495768a405bcdd5374df`.
- Six distinct partner models: RAF1, PIK3CG, RALGDS, SOS1, DARPin K27, DARPin K55.
- Source filter: mutation rows with `ddG_conf == 1`; value semantic remains inferred mutation change in binding free energy (`mean_kcal/mol`).
- Exactly 352 high-confidence mutation identities were common to all six partners.
- Pairwise source-integrity check found zero exactly identical matched mutation values for every partner pair.
- Each outer fold consumed exactly 19 held-out-partner calibration values and scored the remaining 333; calibration/evaluation overlap was zero.

## Frozen primary result
| metric | ACST | zero-target consensus |
|---|---:|---:|
| macro Spearman | **0.730191** | 0.726115 |
| centered RMSE | 0.591380 | **0.580953** |
| top-50 high-value overlap (descriptive) | **0.506667** | 0.486667 |

Paired macro Spearman gain: **+0.004076**.

20,000-repeat held-out-partner bootstrap, seed 20261010:
- ACST: mean `0.730191`, 95% CI `[0.554664, 0.866754]`.
- CONSENSUS: mean `0.726115`, 95% CI `[0.585688, 0.846009]`.
- ACST − CONSENSUS: mean `+0.004076`, 95% CI **`[-0.031489, +0.030976]`**.

ACST beat consensus on **5/6** held-out partner identities.

## Frozen gate decision
- ACST positive lower CI > 0: **PASS**.
- ACST − CONSENSUS lower CI > 0: **FAIL**.
- ACST beats consensus on at least 4/6 partners: **PASS (5/6)**.
- 19 calibration / 333 evaluation / zero overlap: **PASS**.
- source/cohort/partner-distinctness invariants: **PASS**.
- protected final holdout sealed: **PASS**.

Because the paired lower confidence bound crosses zero, the corrected KRAS experiment is a formal **FAIL**. No budget, probe rule, expert family, confidence filter, split, metric or threshold may be retuned on this checkpoint.

## Interpretation
ACST is predictive on KRAS and is directionally better in rank on five of six partners, but this experiment does **not** establish a statistically reliable improvement over the strong zero-target sibling consensus. Centered RMSE is also slightly worse, while top-50 high-value overlap is slightly better. The honest conclusion is **competitive low-shot adaptation, not strict KRAS superiority**.

The earlier Supplementary Table 4 run is excluded from evidence because three nominal partner outcome columns are exactly duplicated in the public file; its strong score is preserved only as an invalidated diagnostic.

Across current families, strict simple-ACST superiority is therefore heterogeneous: SH3 passes; JUN is competitive but its simple ACST-vs-consensus rank CI crosses zero; corrected KRAS is also competitive but its paired CI crosses zero. V24's more complex LLRC arm did achieve a small significant JUN gain, but V25/V26 showed LLRC is not significantly superior to matched simple transfer. This evidence does not support universal ACST superiority and does not yet establish novelty.
