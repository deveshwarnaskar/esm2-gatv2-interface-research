# Cross-predictor disagreement external failure gate — freeze — 2026-10-09

**Status: FROZEN BEFORE THIS GATE'S OUTCOME ANALYSIS. Novelty claim: NONE. Protected project validation/final holdout remain SEALED.**

## Motivation

The bZIP54 external diagnostic shows a large prediction-to-experiment ranking gap, while the 2025 de novo-binder meta-analysis provides public experimentally characterized BindCraft and BoltzGen designs with multiple structure-prediction outputs. Before proposing another architecture, test one narrow failure hypothesis on these independent public outcome datasets: **does disagreement between independent structure predictors carry experimental-failure information beyond their mean confidence?**

Generic ensembling and uncertainty are prior art. A positive result would only justify a narrower mechanistic design audit; it would not establish novelty.

## Frozen public inputs

Use the public `DigBioLab/de_novo_binder_scoring` repository at the currently inspected data revision. Analyze these two released tables separately:

- `analysis/data/bindcraft_predicted_and_experimental_data.csv`;
- `analysis/data/boltzgen_predicted_and_experimental_data.csv`.

Use only rows with a parseable binary `binder` outcome, a non-empty `target_id`, and finite values for all three common interface-confidence measurements:

- `af3_iptm_avg`;
- `boltz_iptm_avg`;
- `colab_iptm_avg`.

No target is removed based on hit rate. Targets with fewer than 5 finite rows are excluded only because a leave-one-target-out fold would be too small to report as a target-level unit; this count rule is frozen before fitting.

## Frozen comparison

For each source independently, use leave-one-target-out logistic regression. Standardization is learned on the training targets only. No held-out target outcome is used for fitting or calibration.

Three nested arms:

- **A / AF3-only:** `af3_iptm_avg`;
- **B / consensus mean:** arithmetic mean of AF3, Boltz, and ColabFold `iptm_avg`;
- **C / disagreement-aware:** consensus mean plus the across-predictor population standard deviation of the three `iptm_avg` values.

Optimization: deterministic full-batch logistic regression, L2 penalty `1e-2` on feature weights only, maximum 5,000 gradient steps, learning rate `0.05`, convergence tolerance `1e-10`. No class reweighting.

Primary metric: binary log loss, first averaged within held-out target and then macro-averaged equally across targets. Secondary: row-level log loss and ROC-AUC when defined.

Uncertainty: deterministic 20,000 bootstrap resamples over held-out targets, seed `20261009`, applied to per-target `C-B` log-loss differences.

## Advancement rule

This hypothesis advances only if **all** are true:

1. C has lower target-macro log loss than B in BindCraft;
2. C has lower target-macro log loss than B in BoltzGen;
3. the combined equal-target bootstrap 95% interval for `C-B` is entirely below zero;
4. C is not worse than A in either source on target-macro log loss.

If the gate fails, record the result and do not create a disagreement-gated sequence architecture from this evidence. If it passes, the next step is still an exact prior-art/mechanism audit, not immediate novelty wording.
