# V49 RA-SACT reproduction guide — 2026-10-11

This guide reproduces the frozen development result and identifies the immutable prospective Rockefeller confirmation. It does not authorize any architecture retuning or use of the original protected PINDER holdout.

## A. Canonical V49 R1 reproduction

Canonical branch:

`research/v49-regime-adaptive-selector-20261010`

Canonical successful audit workflow:

- workflow: `.github/workflows/v49_final_integrity_confirmation.yml`
- run: `38077871933`
- artifact: `v49-final-integrity-confirmation`
- artifact ID: `11679098782`

The workflow itself is the preferred executable reproduction specification. It:

1. installs Python 3.11 and repository test dependencies;
2. runs focused V49 integrity tests;
3. downloads the exact public JUN and SH3 inputs;
4. enforces every frozen SHA-256;
5. runs the unchanged V49 scorer;
6. applies the verification-only historical V37 reference-reproduction correction;
7. mechanically requires `V49_RA_SACT_R1_PASS`;
8. uploads raw/final audit files.

### Frozen public-source hashes

- JUN supplementary workbook: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`
- JUN partner table: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`
- SH3 target sequence table: `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`

The eight SH3 DMS files are individually pinned inside the workflow and must all pass before scoring.

### Expected V49 R1 summary

- status: `V49_RA_SACT_R1_PASS`
- JUN RA-SACT Spearman: `0.6309003078546662`
- JUN ACST Spearman: `0.6152611201673314`
- JUN RA-SACT minus ACST 95% CI: `[0.008127862951971208, 0.02395283411347964]`
- JUN wins over ACST: `34/52`
- JUN eligible folds: `6/6`
- JUN sequence-selected folds: `6/6`
- SH3 RA-SACT Spearman: `0.7661099865047234`
- SH3 SIMPLE_SELECTOR Spearman: `0.7661099865047234`
- SH3 eligible folds: `0/4`
- protected original holdout opened: `false`

## B. Prospective Rockefeller confirmation

The prospective confirmation is intentionally not a development tuning set.

Preregistration branch:

`research/final-rockefeller-prereg-20261011`

Pre-outcome repair/audit branch:

`research/final-rockefeller-preoutcome-repair-20261011`

The first one-shot run stopped **before** outcome download because of a single transcribed LY-CoV016 representation hash typo. The correction was documented while the outcome remained sealed in:

`docs/FINAL_ROCKEFELLER_V49_PREOUTCOME_HASH_AMENDMENT_20261011.md`

The scientific scorer and scorer tests were required to be byte-for-byte unchanged relative to implementation commit:

`ab2e9aa1f0b6994dafebe6ccf9c22fb9572ac8bf`

Canonical repaired one-shot workflow:

- run: `38081174918`
- job: `114298226411`
- artifact: `final-rockefeller-v49-one-shot-repair`
- artifact ID: `11680272398`
- artifact ZIP SHA-256: `9fd58b4e2bb52d61ef3c0f5f4a6bc0e0171c6ab85c1f1372aa45eb6c08bbb32d`

Pinned Rockefeller outcome object SHA-256:

`45c720c9287c05d8855457447093e17b5922502e11d4a99942ccf9386714f409`

### Expected prospective result

- status: `FINAL_CONFIRMATION_PASS`
- target: `C144`
- source contexts: `C105`, `LY-CoV016`, `C002`, `C121`, `C135`, `C110`
- target calibration labels: `19`
- evaluation mutations: `1927`
- evaluation positions: `174`
- gate rho: `-0.007142857142857141`
- one-sided p: `0.40931813637272546`
- gate eligible: `false`
- selected family: `ACST`
- selected ACST candidate: `KNN(k=2)`
- RA-SACT Spearman: `0.41087443383105116`
- centered RMSE: `0.1045070549866008`
- top-50 overlap: `0.68`
- RA-SACT Spearman block-bootstrap 95% CI: `[0.33157029755668427, 0.48830304759308873]`
- RA-SACT minus ACST Spearman: `0.0`
- post-score tuning: `false`
- original protected PINDER holdout opened: `false`

Committed result copy:

`results/final_rockefeller_v49_repair_20261011/result.json`

Interpretation:

The external result confirms V49's **fallback/protection behavior**. Because the gate rejected sequence transfer, RA-SACT equals ACST on C144 by design. It must not be reported as an external RA-SACT-over-ACST performance gain.

## C. What not to do when reproducing

Do not:

- change the calibration budget;
- alter source selection using target outer outcomes;
- alter the Mantel threshold, direction, permutation count or seed after observing results;
- expand the SACT or ACST grids post hoc;
- redesign folds;
- substitute a different partner representation only because it scores better;
- tune on the Rockefeller C144 evaluation outcomes;
- open the original protected PINDER holdout as a debugging/tuning set;
- create V50 from an unfavorable replication without a new prospectively justified protocol.

A faithful reproduction either reproduces the frozen result or records a discrepancy/integrity failure. It does not silently repair scientific choices after scoring.
