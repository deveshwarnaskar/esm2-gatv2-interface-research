# Cross-predictor disagreement external failure gate — result — 2026-10-09

**Status: `CROSS_PREDICTOR_DISAGREEMENT_GATE_FAIL`. Novelty claim: NONE. Protected project validation/final holdout remain SEALED.**

The prospective gate was frozen and pushed before fitting. It used only public experimentally characterized BindCraft and BoltzGen rows with finite AF3/Boltz/ColabFold `iptm_avg` values and a binary binder outcome. Evaluation was leave-one-target-out and macro-averaged over held-out targets.

## Result

### BindCraft

Eligible: 139 rows across 10 targets.

Target-macro log loss:

- AF3-only A: `0.7234741`
- consensus-mean B: `0.7539604`
- mean + cross-predictor disagreement C: `0.7342189`

C improved over B by `-0.0197415`, but the target-bootstrap 95% interval was `[-0.0627489, +0.0320326]`, which crosses zero. C was also worse than AF3-only A.

### BoltzGen

Eligible: 361 rows across 13 targets.

Target-macro log loss:

- AF3-only A: `0.5562130`
- consensus-mean B: `0.5642045`
- mean + disagreement C: `0.5698063`

C was worse than B by `+0.00560183`; its target-bootstrap 95% interval was `[+0.00242001, +0.00909478]`, entirely on the wrong side. C was also worse than AF3-only A.

Across all 23 held-out target units, the equal-target `C-B` difference was `-0.00541703` with bootstrap 95% interval `[-0.0259845, +0.0172216]`.

## Decision

The predeclared advancement rule failed every requirement except `C > B` on the BindCraft point estimate. Therefore **do not create a disagreement-gated sequence architecture from this evidence** and do not tune the disagreement transform after observing this result.

The useful scientific conclusion is narrower: raw disagreement between these three common interface-confidence predictors is not a robust target-generalizing failure signal beyond the mean/AF3 confidence on these two released datasets. The next mechanism must use a different experimentally grounded failure factor rather than another uncertainty statistic.

Raw result: `results/cross_predictor_disagreement_gate_20261009/result.json`.
