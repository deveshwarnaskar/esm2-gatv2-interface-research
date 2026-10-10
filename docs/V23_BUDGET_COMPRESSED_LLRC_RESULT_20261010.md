# V23 Budget-Compressed LLRC — frozen result — 2026-10-10

**FINAL STATUS: PASS. Smallest strict and near-V22 budget: one complete mutation panel (19 target-specific measurements).**

**Novelty claim: NONE. Protected original final holdout: SEALED. V22 remains preserved and its 6-site result was exactly reproduced by the locked reproduction invariant.**

## Frozen study

V23 tested nested calibration budgets of 1..6 complete Myo3 SH3 sites. Site order was selected only from outer-training-partner variance. To make all budgets directly comparable, the same full six-anchor set was excluded from scoring for every budget, leaving the exact same 52 evaluation sites. Each budget selected LLRC rank/ridge hyperparameters by inner leave-one-training-partner-out validation only.

The frozen six-site arm exactly reproduced V22, plain consensus and P0, so the budget study passed its implementation/integrity check.

## Results

| Calibration panels | Target-specific measurements | Fraction of full 1102-mutant landscape | Macro Spearman | V23 - consensus bootstrap mean (95% CI) | Consensus wins | Strict pass | Near V22 |
|---:|---:|---:|---:|---:|---:|---|---|
| **1** | **19** | **1.72%** | **0.765988** | **+0.008338** ([+0.003386,+0.013377]) | **6/8** | **PASS** | **YES** |
| 2 | 38 | 3.45% | 0.759135 | +0.001484 ([-0.004715,+0.007734]) | 5/8 | FAIL | NO |
| 3 | 57 | 5.17% | **0.772225** | **+0.014575** ([+0.009219,+0.020150]) | **7/8** | **PASS** | **YES** |
| 4 | 76 | 6.90% | 0.770753 | +0.013103 ([+0.008021,+0.018168]) | 7/8 | PASS | YES |
| 5 | 95 | 8.62% | 0.771453 | +0.013803 ([+0.008578,+0.018969]) | 7/8 | PASS | YES |
| 6 | 114 | 10.34% | 0.770947 | +0.013297 ([+0.007865,+0.018678]) | 6/8 | PASS | YES |

Frozen same-site baselines are consensus `0.7576501349527665` and P0 `0.3668775303643725`.

The one-panel model also achieved Top-1 `0.521635` and Top-3 `0.764423` on the common 52-site evaluation set.

## Important interpretation

The strongest measurement-efficiency result is that **one carefully selected site, i.e. 19 measured substitutions on a new partner, was sufficient to obtain a statistically supported improvement over sibling-partner consensus while remaining within 0.005 Spearman of frozen V22**.

This is only `19 / 1102 = 1.72%` of the full target-specific mutation landscape.

The relationship with budget is not monotonic: the two-site model failed the strict bootstrap superiority criterion whereas 1 and 3..6 passed. This is not permission to choose a post-hoc custom budget or retune the frozen study. The correct preregistered operating points are therefore:

- **minimum strict-compression operating point: 1 panel / 19 measurements**;
- **minimum strict + near-V22 operating point: 1 panel / 19 measurements**;
- descriptive best mean performance among the frozen budgets occurred at 3 panels (`0.772225`), but it is not a newly selected protocol.

All budgets evaluated the same 52 sites, calibration/evaluation overlap was zero, distribution invariants passed, and the protected final holdout remained sealed.

Focused V23 tests: **5 passed**. Full repository suite after scoring: **217 passed, 3 skipped**.

## Decision

**Keep V23 as the measurement-efficient version of the V22 LLRC mechanism.** Its practical headline is that a single training-selected complete amino-acid substitution panel (19 measurements) can calibrate the partner-specific latent residual strongly enough to beat the no-target-measurement consensus baseline on this SH3 family.

Do not claim worldwide novelty or superiority to BA-DDG, StaB-ddG, ProteinGuide, FSFP, or other systems evaluated under different tasks/access regimes. Independent-family validation is required before promoting the result beyond this SH3 network.

Raw result: `results/v23_budget_compressed_llrc_20261010/result.json`.