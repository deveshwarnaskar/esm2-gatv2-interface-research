# V49 RA-SACT reproduction guide

This guide reproduces the frozen, safe V49 development result. It does not authorize architecture retuning or opening the protected original final holdout.

## 1. Canonical branch and result

Canonical architecture branch:

`research/v49-regime-adaptive-selector-20261010`

Canonical final result commit:

`72283a8b2c043b66a832a0e34b78028eb7308e02`

Protocol freeze:

`341b9186d125e9fcb687cc2635dd97c13ff77fe4`

Implementation milestone:

`836a42e6...`

Integrity execution head:

`71e0ced0c83d24f093e2018e793db2740722a919`

## 2. Canonical integrity workflow

Workflow:

`.github/workflows/v49_final_integrity_confirmation.yml`

GitHub Actions run:

`38077871933`

Artifact:

`v49-final-integrity-confirmation`

Artifact ID:

`11679098782`

Artifact digest:

`sha256:d9f8b85cce20d9ebac40a818f970db5316c977d2633195400ead3e76aa260c2c`

The workflow is the preferred executable reproduction specification. It performs focused integrity tests, exact public-input hash enforcement, the frozen raw V49 scorer, verification-only historical-reference finalization, mechanical decision enforcement, and artifact upload.

## 3. Frozen public-source hashes

Known pinned source hashes include:

- JUN supplementary workbook: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`
- JUN partner table: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`
- SH3 target sequence table: `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`

The individual SH3 DMS files are pinned inside the canonical workflow and must all pass integrity checks before scoring.

## 4. Expected frozen result

Expected status:

`V49_RA_SACT_R1_PASS`

Expected JUN values:

- RA-SACT Spearman: `0.6309003078546662`
- ACST Spearman: `0.6152611201673314`
- difference: `+0.015639187687334796`
- paired 95% CI: `[0.008127862951971208, 0.02395283411347964]`
- wins: `34/52`
- eligible folds: `6/6`
- sequence-selected folds: `6/6`

Expected SH3 values:

- RA-SACT Spearman: `0.7661099865047234`
- SIMPLE_SELECTOR Spearman: `0.7661099865047234`
- eligible folds: `0/4`
- exact fallback equality: true

Expected historical V37 reproduction:

- expected: `0.7587466261808367`
- reproduced: `0.7587466261808368`
- tolerance: `1e-12`

Expected safety/integrity flag:

- protected original holdout opened: `false`

## 5. Historical-reference verification repair

The first raw V49 decision failed only because the current tau-form SACT candidate was mistakenly used to reproduce the historical V37 reference.

Historical V37 used:

`log w_s = -kappa*d_cal - beta*d_seq`

Current V49 SACT uses:

`log w_s = -d_cal/tau - beta*d_seq`.

The verification-only finalizer restored the exact historical kappa semantics. No V49 prediction, gate, fold, budget, threshold, candidate grid, metric, bootstrap, or target outcome changed.

Raw pre-repair result SHA-256:

`1aafc020ad6a999972064491d4e82157adf5aea640d42ad2b29a25330a614273`

Finalized result SHA-256:

`521e19902700459ffd61621ea1ab73476d1c9fa5d2bb5d80e3383e6f811dd6fd`

## 6. Frozen mechanism ablation reproduction

Safe aggregate ablation reference:

- successful workflow run: `38112886403`
- artifact: `v49-frozen-mechanism-ablation`
- artifact ID: `11691724459`
- artifact ZIP SHA-256: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`

All exact reproduction checks passed after restoring the historical V37 helper semantics. The run recorded:

- `protected_holdout_opened = false`
- `posthoc_tuning = false`

The ablation is diagnostic only; it does not authorize architecture search.

## 7. Reproduction checklist

A faithful reproduction must verify:

1. protocol/fold identities match the freeze;
2. calibration and evaluation sets are disjoint;
3. source files match pinned hashes;
4. sequence/source identities match the frozen manifests;
5. target evaluation labels are not used in gating/model selection;
6. the Mantel direction, alpha, permutation count, and seeds are unchanged;
7. ACST and SACT grids are unchanged;
8. exact ties fall back to ACST;
9. the protected original holdout remains unopened;
10. the expected JUN and SH3 summary values reproduce.

## 8. What must not be changed during reproduction

Do not:

- change calibration budgets;
- redesign outer folds;
- alter source selection using target evaluation outcomes;
- change the Mantel threshold, direction, permutation count, or seed after seeing scores;
- expand ACST/SACT candidate grids post hoc;
- substitute a new partner representation because it scores better;
- use ablation outcomes to retune the architecture;
- open the protected final holdout for debugging or model selection;
- create V50 in response to an unfavorable replication.

A reproduction either reproduces the frozen result or records an integrity discrepancy.

## 9. Publication-readiness reproduction boundary

The development result and ablation can be reproduced now. A new independent confirmation must be separately preregistered and must not change V49 based on its outer score.