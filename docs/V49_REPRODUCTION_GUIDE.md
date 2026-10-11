# V49 RA-SACT reproduction guide

This guide reproduces the frozen V49 development result, frozen mechanism ablation, and the completed non-sensitive cyclin/SCAPER independent confirmation. It does not authorize architecture retuning or opening the protected original final holdout.

## 1. Canonical development branch and result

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

Workflow: `.github/workflows/v49_final_integrity_confirmation.yml`

- run: `38077871933`
- artifact: `v49-final-integrity-confirmation`
- artifact ID: `11679098782`
- artifact digest: `sha256:d9f8b85cce20d9ebac40a818f970db5316c977d2633195400ead3e76aa260c2c`

The workflow performs focused integrity tests, exact public-input hash enforcement, the frozen raw V49 scorer, verification-only historical-reference finalization, mechanical decision enforcement, and artifact upload.

## 3. Expected frozen development result

Expected status: `V49_RA_SACT_R1_PASS`

JUN:

- RA-SACT Spearman: `0.6309003078546662`
- ACST Spearman: `0.6152611201673314`
- difference: `+0.015639187687334796`
- paired 95% CI: `[0.008127862951971208, 0.02395283411347964]`
- wins: `34/52`
- eligible folds: `6/6`
- sequence-selected folds: `6/6`

SH3:

- RA-SACT Spearman: `0.7661099865047234`
- SIMPLE_SELECTOR Spearman: `0.7661099865047234`
- eligible folds: `0/4`
- exact fallback equality: true

Historical V37:

- expected: `0.7587466261808367`
- reproduced: `0.7587466261808368`
- tolerance: `1e-12`

Protected original holdout opened: `false`.

## 4. Historical-reference verification repair

Historical V37 used `log w_s = -kappa*d_cal - beta*d_seq`, whereas current V49 SACT uses `log w_s = -d_cal/tau - beta*d_seq`.

The verification-only finalizer restored the exact historical kappa semantics. No V49 prediction, gate, fold, budget, threshold, candidate grid, metric, bootstrap, or target outcome changed.

- raw pre-repair result SHA-256: `1aafc020ad6a999972064491d4e82157adf5aea640d42ad2b29a25330a614273`
- finalized result SHA-256: `521e19902700459ffd61621ea1ab73476d1c9fa5d2bb5d80e3383e6f811dd6fd`

## 5. Frozen mechanism ablation

- workflow run: `38112886403`
- artifact: `v49-frozen-mechanism-ablation`
- artifact ID: `11691724459`
- artifact ZIP SHA-256: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`

The run recorded `protected_holdout_opened=false` and `posthoc_tuning=false`. It is diagnostic only and does not authorize architecture search.

## 6. Independent evidence closure history

### BindingGYM

Outcome-blind geometry qualification failed before outcome inspection. No performance result should be reproduced or claimed.

### KRAS

Preregistered cycle:

`docs/V49_KRAS_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md`

The frozen rule required at least `3000` exact finite shared substitutions across all six contexts. First execution observed `2797` and aborted before outer scoring. Preserve that abort; do not lower the threshold.

### Cyclin / SCAPER — successful independent confirmation

Preregistration:

`docs/V49_CYCLIN_SCAPER_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md`

Preregistration commit:

`8a29a2a2ae8802985e7499faa6e92acf0f8a43e0`

Frozen outcome object:

- paper PMCID: `PMC12356897`
- workbook: `41467_2025_62765_MOESM6_ESM.xlsx`
- workbook SHA-256: `ba82948a298f2980cac41cc1c051dc9113938e2383a2d768dbcf810bf450a6da`
- workbook bytes: `10076782`

Independent confirmation workflow:

`.github/workflows/v49_cyclin_scaper_independent_confirmation.yml`

- run: `38139315394`
- job: `114469698405`
- scoring head: `0424b48f2131f33f4b28f4c02323b210249ff082`
- conclusion: `success`
- artifact: `v49-cyclin-scaper-independent-confirmation`
- artifact ID: `11702445460`
- artifact digest: `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d`

Committed summary:

`results/v49_cyclin_scaper_independent_confirmation_20261011/summary.json`

Expected qualification:

- complete all-context SCAPER substitutions: `245`
- minimum required: `180`
- calibration mutations: `12`
- evaluation mutations: `233`
- evaluation positions: `13`

Expected source-only decision:

- gate rho: `0.07379101394936206`
- one-sided p-value: `0.2881423715256949`
- gate eligible: `false`
- selected family: `ACST`
- selected ACST: `FULL_RIDGE(lambda=100)`
- best ACST inner macro Spearman: `0.7856250687795752`
- best SACT inner macro Spearman: `0.7848936335727811`

Expected independent B3 result:

- RA-SACT Spearman: `0.8579108844389295`
- ACST Spearman: `0.8579108844389295`
- SACT Spearman: `0.7843338152647018`
- RA-SACT centered RMSE: `0.3599674684501973`
- RA-SACT top-10 overlap: `0.3`
- RA-SACT equals ACST exactly: `true`
- RA-SACT minus ACST Spearman: `0.0`
- mutation-level RA-SACT 95% CI: `[0.8106223359080799,0.8921165536153091]`
- position-block RA-SACT 95% CI: `[0.7009344892122974,0.914794867216787]`

This result is an orthogonal motif-level confirmation of fallback/protection, not a second full-protein positive sequence-transfer result.

## 7. Reproduction checklist

A faithful reproduction must verify:

1. frozen V49 and preregistration commits are ancestors of the scoring head;
2. calibration and evaluation sets are disjoint;
3. source objects match pinned hashes;
4. target evaluation labels are not used in gating/model selection;
5. the Mantel direction, alpha, permutation count and seed are unchanged;
6. ACST and SACT grids are unchanged;
7. exact ties and gate-ineligible cases fall back to ACST;
8. independent target/background selection is not changed after outcome access;
9. the protected original holdout remains unopened;
10. the expected JUN, SH3 and cyclin/SCAPER summary values reproduce.

## 8. What must not be changed

Do not:

- change calibration budgets;
- redesign outer folds or independent target selection;
- alter source selection using target evaluation outcomes;
- change the Mantel threshold, direction, permutation count or seed after seeing scores;
- expand ACST/SACT candidate grids post hoc;
- replace the preregistered cyclin partner representation because another representation scores better;
- lower failed BindingGYM/KRAS qualification rules retrospectively;
- use ablation or independent outcomes to retune V49;
- open the protected final holdout for debugging or model selection;
- create V50 in response to an unfavorable replication.

A faithful reproduction either reproduces the frozen result or records an integrity discrepancy.
