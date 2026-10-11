# V49 RA-SACT reproduction guide

This guide reproduces the frozen V49 development result, frozen mechanism ablation, completed non-sensitive cyclin/SCAPER independent confirmation, and the standalone reference-module regression. It does not authorize architecture retuning or opening the protected original final holdout.

## Canonical V49 development result

- branch: `research/v49-regime-adaptive-selector-20261010`
- final result commit: `72283a8b2c043b66a832a0e34b78028eb7308e02`
- protocol freeze: `341b9186d125e9fcb687cc2635dd97c13ff77fe4`
- integrity run: `38077871933`
- artifact ID: `11679098782`
- status: `V49_RA_SACT_R1_PASS`
- protected original holdout opened: `false`

Expected development values:

- JUN RA-SACT `0.6309003078546662`
- JUN ACST `0.6152611201673314`
- JUN delta `+0.015639187687334796`
- JUN 95% CI `[0.008127862951971208,0.02395283411347964]`
- JUN wins `34/52`, gate eligible `6/6`, sequence selected `6/6`
- SH3 RA-SACT = SIMPLE_SELECTOR = `0.7661099865047234`
- SH3 gate eligible `0/4`
- historical V37 expected/reproduced `0.7587466261808367 / 0.7587466261808368`

## Frozen operator semantics

The paper-facing implementation description must preserve the exact code that generated the frozen scores:

- **ACST source matching** uses centered calibration MSE;
- **SACT source weighting** uses raw/uncentered calibration MSE;
- SACT then combines the raw calibration term with normalized Levenshtein partner-sequence distance;
- gate-ineligible cases return ACST exactly;
- exact ACST-vs-SACT inner-score ties return ACST.

The distinction between centered ACST and raw SACT calibration distances is historical frozen behavior, not a new post-result choice. Changing it would define a new method version and is not a V49 reproduction.

## Frozen mechanism ablation

- run: `38112886403`
- artifact ID: `11691724459`
- artifact digest: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`
- posthoc tuning: false
- protected holdout opened: false

## Independent evidence history

### BindingGYM

Outcome-blind geometry qualification failed before outcome inspection. Do not treat it as performance evidence.

### KRAS

The preregistered cycle required at least `3000` exact finite shared substitutions across all six contexts. First execution observed `2797` and aborted before target outer scoring. Do not lower the threshold.

### Cyclin / SCAPER — successful independent confirmation

Preregistration:

`docs/V49_CYCLIN_SCAPER_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md`

Preregistration commit:

`8a29a2a2ae8802985e7499faa6e92acf0f8a43e0`

Frozen outcome object:

- PMCID `PMC12356897`
- workbook `41467_2025_62765_MOESM6_ESM.xlsx`
- SHA-256 `ba82948a298f2980cac41cc1c051dc9113938e2383a2d768dbcf810bf450a6da`

Workflow:

`.github/workflows/v49_cyclin_scaper_independent_confirmation.yml`

- run `38139315394`
- job `114469698405`
- scoring head `0424b48f2131f33f4b28f4c02323b210249ff082`
- artifact ID `11702445460`
- artifact digest `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d`
- conclusion `success`

Expected independent result:

- complete substitutions `245`
- calibration/evaluation `12 / 233`
- gate `rho=0.07379101394936206`, `p=0.2881423715256949`, ineligible
- selected family ACST, `FULL_RIDGE(lambda=100)`
- RA-SACT/ACST Spearman `0.8579108844389295`
- SACT Spearman `0.7843338152647018`
- exact RA-SACT = ACST `true`
- mutation-level RA 95% CI `[0.8106223359080799,0.8921165536153091]`
- position-block RA 95% CI `[0.7009344892122974,0.914794867216787]`

Committed summary:

`results/v49_cyclin_scaper_independent_confirmation_20261011/summary.json`

## Standalone reference implementation

The publication branch contains a dataset-agnostic reference implementation:

- module: `src/v49_ra_sact_reference.py`
- exact-regression tests: `tests/test_v49_ra_sact_reference.py`
- CI workflow: `.github/workflows/v49_reference_module_ci.yml`

The regression tests compare the standalone implementation against the archived V25/V36/V49 operators for:

1. normalized sequence-distance matrices;
2. ACST anchor/evaluation geometry and predictions across all candidates;
3. SACT predictions across the entire frozen `(tau,beta)` grid;
4. the source-only Mantel gate;
5. ACST and SACT source-only candidate selection;
6. the complete source-policy-to-unseen-target prediction path.

Canonical reference-module CI:

- run: `38140133160`
- job: `114472131962`
- conclusion: `success`

The module contains no biological outcome files, no protected-holdout access, and no embedded target sequences.

## Reproduction invariants

A faithful reproduction must keep:

1. frozen V49/preregistration ancestry;
2. disjoint calibration/evaluation sets;
3. pinned source hashes;
4. target evaluation outcomes excluded from gating/selection;
5. unchanged Mantel direction, alpha, permutations and seeds;
6. unchanged ACST/SACT grids;
7. exact ACST fallback for gate-ineligible cases and ties;
8. frozen ACST-centered versus SACT-raw calibration semantics;
9. frozen independent background/target/representation;
10. protected original holdout sealed;
11. expected JUN, SH3 and cyclin summary values;
12. standalone reference-module regression tests passing against archived code.

Do not retrospectively lower failed qualification rules, change the cyclin partner representation because another representation scores better, alter the two frozen calibration-distance definitions, or create V50 in response to any replication result.
