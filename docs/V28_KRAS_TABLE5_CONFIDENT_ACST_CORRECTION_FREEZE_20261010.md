# V28 KRAS Table 5 high-confidence ACST correction — frozen protocol — 2026-10-10

**Status: FROZEN BEFORE CORRECTED V28 OUTER SCORING. Novelty claim: NONE. Protected final holdout remains sealed.**

## Why this correction exists
Supplementary Table 4 cannot support a clean six-partner replication because its SOS1, DARPin K27 and DARPin K55 outcome columns are publicly reported as exactly duplicated. Preserve that numerical run only as an invalidated diagnostic.

## Frozen source
Use Weng et al. Supplementary Table 5 `supp_table5_free_energies.xlsx`, SHA256 `a517f2493f5edf5a70e2f6cfd948461f17a7bf8f1c0d495768a405bcdd5374df`.
Use exactly six partner assays: `RAF1`, `PIK3CG`, `RALGDS`, `SOS1`, `DARPin K27`, `DARPin K55`.
Use source column `mean_kcal/mol` only for mutation rows (`id != WT`) with source confidence flag `ddG_conf == 1`. Preserve the source semantic: inferred mutation change in binding free energy; do not rename it measured Kd or direct affinity.

## Score-blind integrity audit
The intersection contains exactly **352 high-confidence mutation identities** present in all six partner assays. Across those identities, every pair of partner landscapes has zero exactly identical matched values, so the Table 4 duplication defect is not reproduced in this Table 5 cohort. If the implementation does not reproduce exactly 352 common mutations, STOP before scoring.

## Frozen access and split
Use six leave-one-partner-out outer folds. For each fold, only the five outer-training landscapes may rank probes and select an expert. Rank all 352 mutation probes by cross-training-partner variance with deterministic mutation-key tie breaking. Consume exactly **19** held-out-partner calibration values and exclude them from scoring, leaving exactly **333** unseen mutations.

## Frozen model family
Reuse the V27 ACST component and exact expert family unchanged: CONSENSUS; NEAREST; KNN k={2,3,5,10}; SOFTMAX tau={0.1,1,10,100}; FULL_RIDGE lambda={0.01,0.1,1,10,100}. Select one expert per outer fold by leave-one-training-partner-out inner macro Spearman. Every inner split recomputes its own top-19 probes using only its source partners. No structure, ProteinMPNN, ESM, LLRC/SVD, new hyperparameter or post-result rescue is allowed.

## Metrics and uncertainty
Primary: Spearman over the 333 unmeasured mutation free-energy changes, then equal-weight macro over the six partners. Baseline: zero-target-data mean sibling-partner CONSENSUS. Secondary: centered RMSE and top-50 high-value overlap (descriptive only; higher numeric ddG is not called biologically better).
Bootstrap: 20,000 repeats, seed `20261010`, resampling the six held-out partner identities with replacement. Report ACST, CONSENSUS and paired ACST-CONSENSUS.

## Frozen PASS gate
Corrected V28 is a strict KRAS replication PASS only if: (1) ACST bootstrap lower 95% bound > 0; (2) paired ACST-CONSENSUS lower 95% bound > 0; (3) ACST beats consensus on at least 4/6 held-out partners; (4) exactly 19 calibration and 333 evaluation mutations are used with zero overlap; (5) source hash, 352-mutation cohort and partner-distinctness invariants pass; and (6) protected final holdout remains sealed.

If criteria 2 or 3 fail, preserve the failure and do not alter source filtering, budget, experts, probe rule, metrics or thresholds.
