# V49 reference-reproduction integrity repair — 2026-10-11

**STATUS: VERIFICATION-ONLY REPAIR. NO SCIENTIFIC CHOICE CHANGED. PROTECTED FINAL HOLDOUT REMAINS SEALED.**

The frozen V49 protocol requires exact reproduction of the historical V37 SH3 SACT reference metric while also defining the V49 SH3 sequence-aware candidate with the V36-style parameterization

`log w_s = -d_cal/tau - beta*d_seq`.

A post-run audit found that the historical V37 SH3 stress-test implementation did **not** use that parameterization. Its frozen code used

`log w_s = -kappa*d_cal - beta*d_seq`

with `kappa in {0.1, 1, 10, 100}` and `beta in {0, 0.5, 1, 2, 4, 8, 16}`. The historical V37 result therefore cannot be reproduced by treating the current V49 tau-based SH3 candidate arm as if it were the historical V37 reference arm.

This is a verification defect, not an unfavorable scientific result and not permission to retune V49. The V49 regime gate, folds, calibration budgets, candidate policy, metrics, thresholds, tie-breaking, JUN predictions, SH3 fallback predictions, and all outer outcomes remain unchanged.

## Frozen provenance that determines the repair

Historical V37 branch: `research/v37-sact-sh3-independent-stress-test-20261010`.

Historical V37 result: macro SH3 SACT Spearman `0.7587466261808367`, reported as `0.758747`, with training-only selections:

- fold 0: `kappa=100`, `beta=0`
- fold 1: `kappa=10`, `beta=16`
- fold 2: `kappa=10`, `beta=0`
- fold 3: `kappa=100`, `beta=0.5`

The V49 candidate itself remains exactly the tau-based policy already frozen in `docs/V49_REGIME_ADAPTIVE_SELECTOR_FREEZE_20261010.md`. The historical kappa-based evaluator is used **only** to satisfy the integrity requirement that the old V37 reference can be reproduced from the same pinned SH3 source bytes.

## Allowed repair

A new verification-only finalizer may:

1. read the already-produced V49 raw result without changing any V49 prediction;
2. recompute the historical V37 reference using its exact kappa semantics and the same pinned SH3 DMS/partner-sequence bytes;
3. verify the historical V37 macro metric and fold selections against the committed V37 result;
4. replace only the defective `reference_metrics_reproduce` bookkeeping in a separate finalized result;
5. require every other frozen V49 check to remain unchanged and true;
6. preserve the raw pre-repair result for audit.

The finalizer must refuse to promote V49 if any non-reference frozen check failed, if the historical V37 reproduction fails, if source integrity changes, or if the protected final holdout was opened.

## Explicitly forbidden

This repair must not change the V49 candidate formula, candidate grid, Mantel gate, calibration/evaluation geometry, source data, outer predictions, bootstrap, metrics, thresholds, pass criteria, or claim language. It must not use the observed V49 scores to choose a new model or new hyperparameters.

If the historical V37 reference reproduces and all other frozen V49 checks were already true, the corrected V49 status is determined mechanically by the original ten frozen criteria. Otherwise the result remains non-passing and must be preserved.
