# Sequential experimental-survival factorization gate — result — 2026-10-09

**Status: `SEQUENTIAL_EXPERIMENTAL_SURVIVAL_GATE_PASS`. Novelty claim: NONE. Protected project validation/final holdout remain SEALED.**

The gate was frozen and pushed before this comparison. It used all 11,984 public Bits-to-Binders designs from 28 submitting teams and evaluated final CD20-specific enrichment in leave-one-team-out folds using only deterministic sequence descriptors.

## Frozen comparison

- **A direct-linear:** one logistic model of final enrichment.
- **B direct-capacity control:** a 2-hidden-unit direct final-enrichment MLP with approximately the parameter budget of two logistic heads.
- **C sequential-survival:** `P(Up|sequence) = P(Detected|sequence) * P(Up|Detected,sequence)`, with the second head trained only on experimentally detected/recovered rows.

No held-out team outcome was used for fitting or calibration.

## Primary result

Team-macro final-enrichment binary log loss, lower is better:

- A direct-linear: **0.2141475**
- B direct-capacity: **0.2206379**
- C sequential-survival: **0.2019383**

The frozen primary comparison was:

`C - B = -0.01869964`

with deterministic 20,000-team-bootstrap 95% interval:

**`[-0.02837841, -0.01059295]`**.

C beat B in **25/28 = 89.29%** of held-out teams. C also beat the simpler direct-linear A.

All four predeclared advancement checks passed:

1. C beats B on team-macro log loss: PASS;
2. bootstrap upper bound for `C-B` is below zero: PASS;
3. C beats A: PASS;
4. at least 60% of held-out teams improve: PASS (`89.29%`).

## Interpretation boundary

This is the first post-V18 mechanism diagnostic in the current search that passes its prospective gate. It demonstrates that respecting the observed experimental risk set — first model recovery/detection, then model enrichment conditional on having reached that gate — carries generalizable information across independent design teams that a similarly sized direct final-outcome model does not capture in this CD20 benchmark.

It does **not** establish a novel protein-design architecture, target-family generalization, binding affinity improvement, or prospective wet-lab success. The source has one biological target, and the representation here is deliberately simple.

Multi-stage screening, multiobjective optimization, survival/hazard models, and failure-mode analysis are individually established prior art. The only architecture question now worth auditing is much narrower: whether a normalized inverse-folding distribution has previously been trained with **experimentally observed conditional-at-risk failure heads whose log-survival contributions are tied directly to the same amino-acid design logits**, rather than used as post-hoc filters or independent reward models.

## Decision

**Advance only to an exact mechanism/prior-art audit and an independent-target data search. Do not yet call the architecture novel and do not open protected holdouts.**

Raw result: `results/sequential_experimental_survival_gate_20261009/result.json`.
