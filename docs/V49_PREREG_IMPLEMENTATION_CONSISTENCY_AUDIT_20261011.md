# V49 RA-SACT preregistration/implementation consistency audit — 2026-10-11

## Status

**Audit complete. A genuine JUN specification/executable mismatch exists, but the literal preregistered centered formulation still passes all frozen JUN R1 decision checks.**

This is a post-hoc protocol-fidelity audit. It is **not** architecture search, does not retune V49, does not change the historical result, and never reads the protected PINDER final holdout.

## Discrepancy found

The frozen V49 preregistration at commit `341b9186d125e9fcb687cc2635dd97c13ff77fe4` describes the JUN SACT calibration mismatch as the exact V25 **centered** calibration MSE.

The first V49 executable at commit `836a42e6e5bb850691c446b7a0d7def69a846743` instead calls the historical V36 SACT implementation. V36 computes an **uncentered/raw** anchor MSE before applying the sequence-distance term.

This is a real protocol-description discrepancy. It must not be hidden by rewriting the historical freeze document or by silently changing the frozen executable after seeing the result.

The issue was already foreshadowed in the independent V35/V36 audit, which had documented that V36's raw-MSE operator is not algebraically identical to the centered V25 calibration operator.

## Audit design

The audit kept fixed:

- the exact hash-verified public JUN workbook;
- the exact frozen JUN partner table;
- the 52 partner contexts;
- the 294 complete mutation features;
- the six outer folds;
- the 12 calibration / 282 evaluation geometry;
- the V49 source-only Mantel gate and constants;
- the original ACST candidate grid;
- the original SACT `tau x beta` candidate grid;
- training-only candidate selection and ACST tie preference;
- the primary Spearman metric;
- the original 20,000-repeat paired bootstrap;
- the original R1 JUN decision thresholds.

Only the disputed calibration-distance definition was switched for the literal-preregistration arm: centered V25 calibration MSE plus the same V36 sequence-distance term/grid.

## Exact result

### Historical executable reproduction

The historical uncentered/raw-MSE SACT path reproduced exactly:

- macro Spearman: `0.6309003078546662`;
- expected historical V36/V49 value: `0.6309003078546662`;
- agreement at `1e-12`: **true**.

### Literal preregistration wording

Using centered V25 calibration MSE exactly as written in the freeze:

- RA-SACT macro Spearman: `0.629514616248405`;
- matched ACST macro Spearman: `0.6152611201673314`;
- mean RA-SACT minus ACST: `+0.014253496081073654`;
- paired-bootstrap 95% CI: `[+0.005548240317925561, +0.023189010553510737]`;
- wins over ACST: `36/52`;
- source-only gate eligible: `6/6` folds;
- sequence-aware expert selected: `6/6` folds.

All four frozen JUN R1 checks remain **PASS**:

1. gate eligible in at least 4/6 folds — PASS (`6/6`);
2. sequence-aware expert selected in at least 4/6 folds — PASS (`6/6`);
3. lower 95% CI of RA-SACT minus ACST above zero — PASS (`+0.005548...`);
4. RA-SACT beats ACST on at least 31/52 targets — PASS (`36/52`).

### Difference between literal wording and historical executable

- macro Spearman difference, centered minus historical: `-0.0013856916062612301`;
- byte-identical target predictions: `0/52`.

Therefore the discrepancy is **not** numerically irrelevant: it changes every target prediction and changes the selected `tau` values. However, it does **not** change the qualitative JUN R1 decision under the originally frozen thresholds.

## Fold-level selection consequence

Under the literal centered formulation, all six folds remain gate-eligible and select SACT. The centered SACT best candidate is `tau=0.1, beta=4` in folds 0, 1, 2, 4 and 5, and `tau=0.1, beta=8` in fold 3.

The historical raw-MSE executable selected `beta=4` in all six folds, with `tau=10` in folds 0, 1, 3, 4 and 5 and `tau=1` in fold 2.

This confirms that the mismatch changes the actual fitted transfer weights rather than merely a prose label.

## Reproducibility evidence

Canonical successful audit:

- GitHub Actions run: `38138146294`;
- job: `114466197681`;
- workflow head: `d20ddcfd69d294c2e2ef7b16e90b32306deccdaf`;
- artifact: `v49-jun-centering-consistency-audit`;
- artifact ID: `11702212245`;
- artifact digest: `sha256:4f90dc7902038717ef340100b9e46819efbf62551706c02b0ab84472450d6c25`;
- committed compact summary: `results/v49_jun_centering_consistency_20261011/summary.json`.

Source hashes verified by the workflow:

- JUN workbook SHA-256: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`;
- JUN partner table SHA-256: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.

## Publication consequence

The paper must distinguish two facts:

1. **Historical executed V49/JUN evidence:** the committed V49 scorer inherited the V36 raw/uncentered calibration MSE and produced macro Spearman `0.6309003078546662`.
2. **Literal freeze-wording sensitivity audit:** substituting the centered V25 mismatch described in the preregistration changes predictions and lowers macro Spearman slightly to `0.629514616248405`, but all preregistered JUN R1 decision checks still pass.

The manuscript must not say that the historical V49 JUN execution was byte-equivalent to the centered formula written in the freeze. It may say that the protocol-description discrepancy was discovered post hoc, independently audited without retuning, and did not reverse the frozen JUN decision.

## Integrity statement

- historical freeze rewritten: **false**;
- historical scorer changed: **false**;
- architecture retuned: **false**;
- thresholds changed: **false**;
- candidate grids changed: **false**;
- post-hoc rescue performed: **false**;
- original protected PINDER final holdout opened: **false**.

This discrepancy should be disclosed as a reproducibility limitation and corrected in the paper's method description by describing the historical executable faithfully while presenting the literal-freeze audit as a sensitivity analysis.
