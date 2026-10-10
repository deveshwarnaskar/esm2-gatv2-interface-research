# V32 Diverse Calibration Probe Selection — ParE3/ParD3 frozen protocol — 2026-10-10

**STATUS: FROZEN BEFORE OUTER SCORING. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
V29 showed that ACST significantly improves over zero-target consensus on the independent ParE3/ParD3 system using 19 highest-variance calibration substitutions. V32 asks a narrower performance question: can the same 19-measurement budget become more informative if calibration mutations are selected for *diversity of context response*, rather than variance alone?

## Frozen source and cohort
Reuse V29 exactly:
- Ding et al., Nature Ecology & Evolution 2022, DOI `10.1038/s41559-022-01688-0`.
- source repository `ddingding/coevolution_mechanism` pinned at `4a03f7a105a2606e812dd8a4fa88272519ddab86`;
- 36 high-antitoxin ParD3 mutant-background contexts;
- 1,931 canonical ParE3 toxin substitutions shared across all contexts;
- 102 toxin positions;
- source endpoint `mean_fit`;
- exactly 19 target-specific calibration measurements and 1,912 scored substitutions per held-out context.

## Frozen baseline
The baseline is the exact V29 ACST procedure:
1. choose the ACST expert by leave-one-training-context-out inner validation;
2. calibration set = 19 highest-variance mutations among training contexts;
3. predict the held-out context with the chosen ACST expert;
4. score the 1,912 non-calibration mutations.

Expected exact reproduction:
- V29 ACST macro Spearman `0.432863` (full-precision value from frozen result is authoritative);
- V29 consensus macro Spearman `0.404470`;
- V29 ACST-consensus paired gain `+0.028393`;
- 29/36 held-out contexts beating consensus.

## V32 probe-selection mechanism: Diverse Calibration (DCAL)
For each outer training matrix `S` with rows = sibling contexts and columns = mutations:
1. center each mutation column across training contexts: `Z = S - mean(S, axis=0)`;
2. select 19 mutation columns by deterministic greedy column-pivoted Gram-Schmidt;
3. at step 1 choose the column with largest squared centered norm (equivalent to highest variance up to a constant);
4. at each later step, orthogonalize every remaining mutation-response vector against the span of already selected vectors and choose the mutation with largest residual squared norm;
5. exact score ties are broken by the frozen mutation-key order.

This is a fixed, hyperparameter-free selection rule. It rewards both between-context variation and non-redundant response geometry. It is standard experimental-design / pivoted-QR mathematics, so no operator-level novelty is claimed.

## Matched predictor and inner selection
DCAL changes **only the calibration mutation set**. The ACST expert family and `predict_profile` implementation are unchanged.

For the DCAL arm, expert selection is recomputed by leave-one-training-context-out inner validation using DCAL probes inside every pseudo-held-out split. The V29 baseline expert is independently reproduced using V29 variance probes. No outer-held-out unmeasured value may influence probe selection or expert selection.

## Primary metric
Macro held-out-context Spearman on the 1,912 unmeasured substitutions.

Secondary descriptive metrics:
- centered RMSE;
- top-50 high-value overlap.

## Frozen strict success gate
V32 is promoted only if **all** criteria pass:
1. DCAL-ACST bootstrap lower 95% bound > 0;
2. DCAL-ACST beats V29 variance-probe ACST on at least 22/36 held-out contexts;
3. DCAL-ACST positive bootstrap lower 95% bound > 0;
4. exact V29 ACST macro reproduction;
5. exact V29 consensus macro reproduction;
6. exactly 19 calibration and 1,912 evaluation substitutions in every context;
7. zero calibration/evaluation overlap;
8. source/cohort invariants pass;
9. protected final holdout remains sealed.

Bootstrap: 20,000 held-out-context resamples, seed `20261010`, paired for DCAL minus V29 ACST.

If any criterion fails, preserve the result as a negative/partial checkpoint and do not alter the selection rule, budget, thresholds, or metric after seeing outer outcomes.

## Interpretation boundary
A PASS would show that active/diverse experimental calibration can improve low-shot partner-context landscape completion at the same experimental cost. It would **not** establish mathematical novelty, because pivoted QR / optimal experimental design is established. Any eventual contribution would remain the protein interaction-context formulation, experimental access regime, and empirical validation.

## Pre-score fairness clarification — common blind comparison set
Because V29 variance probes and V32 DCAL probes need not be the same 19 mutations, the strict head-to-head must not compare scores on two different evaluation sets or score either method on a mutation it observed.

Therefore, **before any V32 outer score is computed**, the primary paired comparison is clarified as follows:
- `A_var` = 19 V29 variance-probe calibration mutations;
- `A_dcal` = 19 V32 DCAL calibration mutations;
- `E_common` = all 1,931 mutations excluding `A_var ∪ A_dcal`;
- both ACST predictions are scored on exactly the same `E_common` for the strict DCAL-vs-V29 comparison;
- `E_common` must contain between 1,893 and 1,912 mutations and have zero overlap with either calibration set.

Each arm's operational "predict everything else after spending 19 measurements" score on its own 1,912 unmeasured mutations is also recorded descriptively, and the exact historical V29 operational score must reproduce. However, frozen success criteria 1 and 2 (paired CI and >=22/36 wins) use the **common blind set**. Criteria 6–7 are correspondingly interpreted as exactly 19 calibration mutations per arm, exactly 1,912 own-unmeasured mutations per arm, and a valid common blind set with zero overlap with either arm's calibration values.

This clarification changes no mutation-selection rule, predictor, budget, hyperparameter, source, fold, metric family, bootstrap seed, or pass threshold; it only prevents asymmetric evaluation leakage. It is committed before outer V32 scoring.
