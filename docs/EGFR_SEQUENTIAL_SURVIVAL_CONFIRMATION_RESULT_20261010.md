# EGFR sequential-survival independent-target confirmation — result — 2026-10-10

**Status: `EGFR_SEQUENTIAL_SURVIVAL_CONFIRMATION_FAIL`. Novelty claim: NONE. Protected project validation/final holdout remain SEALED.**

The EGFR protocol was frozen and pushed at commit `8114a802b04815e1a6f3683df5d301f889cd5a09` before this model comparison. This run used the public Adaptyv Bio EGFR Competition Round 2 `results/result_summary.csv` bytes (SHA256 `b98dd231fa663e10e2768ad0cb7c8b33ba993bc809bd6168390ac87120ce3b7b`) and exactly the sequence descriptors, optimizer, fixed 2,000-step budget, and three-arm comparison specified in the freeze.

## Frozen cohort

The public table contributed 400 named-user rows after excluding rows without a username. The released labels contained 22 `expression=none` rows; these were final binding failures but were excluded from the conditional binding-head loss exactly as frozen. Applying the count-only minimum of five released designs per username yielded **265 eligible rows across 47 held-out usernames**.

## Primary result

Username-macro final-binding binary log loss, lower is better:

- A direct-linear: **0.4975948**
- B direct-capacity: **0.6523852**
- C sequential-survival: **0.5187508**

C therefore beat the matched-capacity direct model B by `-0.1336344` macro log loss, but it **did not beat the simpler direct-linear model A**.

The deterministic 20,000-username bootstrap for `C-B` was:

`[-0.3343336, +0.0386864]`

so the interval crossed zero. C beat B in only **22/47 = 46.81%** of held-out usernames, below the frozen 60% requirement.

## Frozen decision checks

1. C beats B on username-macro final-binding log loss: **PASS**.
2. C beats A: **FAIL**.
3. Bootstrap 95% upper bound for `C-B` is below zero: **FAIL**.
4. C beats B in at least 60% of held-out usernames: **FAIL** (`46.81%`).

The independent-target confirmation therefore **fails**.

## Interpretation

The earlier CD20 result remains a valid positive result on its own dataset, but this EGFR replication shows that the sequential experimental-survival factorization is **not robustly target/context general under the frozen test**. The much larger apparent advantage over the two-hidden-unit capacity control is not sufficient because it is heterogeneous across usernames and the simpler direct-linear model is better overall.

Per the preregistered stop rule, do **not** integrate this mechanism into the amino-acid design distribution and do not claim a novel architecture from it. Do not retune hidden size, username threshold, optimizer, label definitions, or sequence descriptors after seeing this result and call it the same confirmation.

The next architecture search must use a genuinely different experimentally grounded mechanism or elevate the project contribution toward the controlled negative/positive benchmark findings already accumulated. The original final holdout remains unopened.

Raw machine-readable result: `results/egfr_sequential_survival_confirmation_20261010/result.json`.
