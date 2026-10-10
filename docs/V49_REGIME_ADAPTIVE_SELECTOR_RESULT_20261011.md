# V49 Regime-Adaptive Sequence-Calibrated Transfer — final R1 result — 2026-10-11

**FINAL STATUS: `V49_RA_SACT_R1_PASS`. Novel mathematical architecture claim: NONE. Protected final holdout: SEALED.**

Frozen protocol: `docs/V49_REGIME_ADAPTIVE_SELECTOR_FREEZE_20261010.md`, freeze commit `341b9186d125e9fcb687cc2635dd97c13ff77fe4`.

Final independent execution of the frozen code and exact hash-pinned public inputs was performed by GitHub Actions run `38077871933` at head `71e0ced0c83d24f093e2018e793db2740722a919`. The workflow completed successfully, including focused integrity tests, exact source-hash enforcement, the unchanged V49 raw scorer, a verification-only historical-reference finalizer, mechanical enforcement of the frozen decision, and artifact upload.

## Result

All ten frozen R1 checks pass after correcting one verification-only bookkeeping defect in the raw scorer.

### JUN / bZIP retention

| Quantity | Result |
|---|---:|
| RA-SACT macro Spearman | `0.6309003078546662` |
| ACST macro Spearman | `0.6152611201673314` |
| RA-SACT − ACST | `+0.015639187687334796` |
| paired 95% CI | `[+0.008127862951971208, +0.02395283411347964]` |
| held-out partner wins over ACST | `34/52` |
| sequence gate eligible | `6/6` folds |
| sequence-aware expert selected | `6/6` folds |

Thus the frozen RA-SACT policy retains the previously established JUN sequence-aware gain under the R1 criteria.

### Myo3 SH3 protection

| Quantity | Result |
|---|---:|
| sequence gate eligible | `0/4` folds |
| RA-SACT macro Spearman | `0.7661099865047234` |
| exact SIMPLE_SELECTOR macro Spearman | `0.7661099865047234` |
| fallback prediction equality | PASS |

Thus the training-only regime gate rejects the sequence channel in every SH3 fold and reproduces the strong experimental-only fallback exactly, satisfying the frozen protection requirement.

## Historical V37 reference integrity repair

The first raw V49 execution labeled R1 as FAIL only because `reference_metrics_reproduce` was false. The audit established that this was not a scientific failure of RA-SACT.

The historical V37 SH3 stress-test implementation used

`log w_s = -kappa*d_cal - beta*d_seq`,

whereas the frozen V49 candidate uses

`log w_s = -d_cal/tau - beta*d_seq`.

The raw V49 runner incorrectly used the current tau-based candidate arm as the historical V37 reference reproduction. No candidate prediction, gate, fold, calibration budget, metric, threshold, bootstrap, or outcome was changed to repair this.

The verification-only finalizer recomputed historical V37 with its exact frozen kappa semantics. It reproduced:

- expected V37 macro Spearman `0.7587466261808367`;
- recomputed macro Spearman `0.7587466261808368`;
- numerical match within `1e-12`;
- fold 0 selection `kappa=100, beta=0`;
- fold 1 selection `kappa=10, beta=16`;
- fold 2 selection `kappa=10, beta=0`;
- fold 3 selection `kappa=100, beta=0.5`.

This converts the sole defective integrity check to PASS while leaving every scientific V49 result unchanged. The raw pre-repair result is identified by SHA-256 `1aafc020ad6a999972064491d4e82157adf5aea640d42ad2b29a25330a614273`; the finalized result SHA-256 is `521e19902700459ffd61621ea1ab73476d1c9fa5d2bb5d80e3383e6f811dd6fd`.

## Full frozen gate

| Frozen requirement | Outcome |
|---|---|
| historical reference metrics reproduce | PASS |
| frozen geometry / zero overlap | PASS |
| source and sequence integrity | PASS |
| protected final holdout sealed | PASS |
| JUN gate eligible ≥4/6 | PASS (`6/6`) |
| JUN beta>0 SACT selected ≥4/6 | PASS (`6/6`) |
| JUN RA-SACT−ACST bootstrap lower bound >0 | PASS |
| JUN wins ≥31/52 | PASS (`34/52`) |
| SH3 gate ineligible 4/4 | PASS (`4/4`) |
| SH3 exact V26 fallback | PASS |

## Verification and provenance

The normal V49 verification workflow at the same head completed successfully, including focused V49 tests and the full repository regression suite. Both the JUN frozen-source probe and the SH3 target-provenance probe also completed successfully.

The final integrity workflow artifact is `v49-final-integrity-confirmation`, artifact ID `11679098782`, digest `sha256:d9f8b85cce20d9ebac40a818f970db5316c977d2633195400ead3e76aa260c2c`. A compact permanent summary is committed at `results/v49_regime_adaptive_selector_20261011/summary.json`.

## Decision and claim boundary

Per the prospectively frozen stop rule, **RA-SACT is now frozen as the final R1 development policy. Open-ended V50/V51 architecture search must stop.** The remaining work is evidence closure: apply the already-defined R2 result, complete a fully specified final preregistration, and only then perform the protected one-shot confirmation.

This R1 PASS does **not** establish worldwide method novelty, a novel attention mechanism, a novel collaborative-filtering primitive, or prospective binder-design success. The potentially distinctive claim remains the narrow low-shot unseen interaction/context landscape-completion formulation and must survive the final prior-art and confirmation stages.
