# V23 Budget-Compressed LLRC — frozen protocol — 2026-10-10

**Purpose:** determine the minimum held-out-partner calibration budget that preserves the V22 low-shot advantage without reusing V22 outer results for tuning.

**Base:** branch point `9e65ba7f6403b0e23c2342013c21f7f80d650d8a` (V22 strict-upgrade checkpoint).

## Frozen design

- Same complete-58 Myo3 SH3 cohort, same eight partners, same four held-out-partner folds as V22.
- Budgets are fixed at **1, 2, 3, 4, 5, 6 complete mutation panels** per held-out partner. Each panel contains 19 non-WT substitutions.
- For every outer fold, rank all 58 sites by mean cross-partner mutation variance using only the six outer-training partners. The top six sites define a nested calibration ordering.
- Budget `k` uses only the first `k` sites of that training-only ordering to infer the held-out partner latent coefficients.
- **All budgets are evaluated on the exact same 52 sites:** the full top-six anchor set is excluded from evaluation even when `k < 6`. This prevents a smaller budget from receiving an easier or larger evaluation set.
- V23 reuses the V22 LLRC mechanism: training-partner consensus + low-rank residual basis + ridge inference of held-out partner coefficients. ProteinMPNN blending remains an allowed inner-selected expert exactly as in V22.
- Frozen hyperparameter family: ranks 1..5, lambda in {0, 0.01, 0.1, 1, 10}, beta in {0, 0.25, 0.5}, plus consensus and P0 fallbacks.
- Hyperparameters are selected separately for each budget by leave-one-training-partner-out inner validation. Inner held-out partners use the same nested top-six rule computed only from their inner source partners.
- No protected project final holdout may be opened.

## Frozen baselines / reproduction invariants

On the common 52-site evaluation set:

- budget 6 must reproduce V22 macro Spearman `0.7709471997300944` within numerical tolerance;
- consensus must reproduce `0.7576501349527665`;
- P0 must reproduce `0.3668775303643725`.

Failure of these invariants invalidates the run rather than permitting adjustment.

## Frozen decision rules

For each budget `k`:

1. positive V23 bootstrap lower bound > 0;
2. V23-P0 bootstrap lower bound > 0;
3. V23-consensus bootstrap lower bound > 0;
4. V23 beats consensus on at least 5/8 held-out partners;
5. exactly `k` calibration panels are consumed per held-out partner;
6. zero calibration/evaluation overlap;
7. normalized 20-AA distribution invariant passes;
8. protected final holdout remains sealed.

A budget satisfying all eight is a **STRICT COMPRESSION PASS**.

A passed budget is additionally **NEAR-V22** if its macro Spearman is no more than `0.005` below the frozen six-site V22 value.

Primary reported operating point: the **smallest strict-compression budget**. Secondary operating point: the **smallest strict + near-V22 budget**.

No post-result change to budgets, anchor ranking, hyperparameters, thresholds, or evaluation sites is permitted on this branch.

**Novelty claim: NONE.** This is a performance/measurement-efficiency study of the existing V22 mechanism.