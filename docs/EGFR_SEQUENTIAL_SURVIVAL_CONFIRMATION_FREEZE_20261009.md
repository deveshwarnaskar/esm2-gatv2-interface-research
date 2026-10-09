# EGFR sequential-survival independent-target confirmation — freeze — 2026-10-09

**Status: FROZEN BEFORE MODEL COMPARISON. Novelty claim: NONE. Protected project validation/final holdout remain SEALED.**

## Purpose

The Bits-to-Binders CD20 gate prospectively favored a conditional experimental-survival factorization over direct final-outcome models across held-out submitting teams. Before using that result to justify any inverse-folding architecture, require replication on a different biological target, different experimental platform, different submitting population, and independently released dataset.

Use Adaptyv Bio EGFR Competition Round 2, public `results/result_summary.csv`. The source README states that protein synthesis was quantified first; sequences yielding less than `0.02 ug/mL` were excluded from further binding characterization. Binding was then measured by BLI. In the released table, `expression == "none"` corresponds to the no-expression/no-binding-characterization state and `binding == "unknown"`; all rows with expression `high`, `medium`, or `low` have a binary binding result.

## Frozen labels

Define the first gate:

`Expressed = (expression != "none")`.

Define final pipeline success:

`Bound = (binding == "true")`.

Rows that fail expression are final failures (`Bound=0`) because they cannot reach the binding assay, but they are **not** supplied as negative examples to the conditional binding head.

The factorized probability is:

`P(Bound | sequence) = P(Expressed | sequence) * P(Bound | Expressed, sequence)`.

## Frozen representation and models

Reuse **exactly** the sequence descriptor set and optimization protocol frozen for the CD20 gate; no feature additions or hyperparameter changes are allowed after the CD20 result:

- 20 amino-acid fractions;
- normalized length;
- K+E, D+E, K+R fractions;
- hydrophobic (`AVILMFWY`) and aromatic (`FWY`) fractions;
- glycine, proline, cysteine fractions.

Compare the same three arms:

- A direct-linear final-binding logistic model;
- B direct-capacity final-binding MLP with 2 tanh hidden units;
- C sequential-survival with an expression logistic head and a conditional-binding logistic head.

Optimization stays seed `20261009`, unweighted BCE, Adam `lr=0.01`, weight decay `1e-3`, 2,000 fixed steps, no held-out-group tuning.

## Frozen split and metric

Use leave-one-`username`-out evaluation. Include usernames with at least **5** released designs, a count-only rule frozen before fitting. Standardization is learned from training users only.

Primary metric: final `Bound` log loss, averaged within held-out username then macro-averaged equally across usernames.

Use 20,000 deterministic username-bootstrap resamples for `C-B`, seed `20261009`.

## Confirmation rule

Treat EGFR as a replication only if all are true:

1. C beats B on username-macro final-binding log loss;
2. C beats A;
3. bootstrap 95% upper bound for `C-B` is below zero;
4. C beats B in at least 60% of held-out usernames.

Failure means the CD20 result is target/context-specific and the sequential-survival mechanism does not advance. Pass means only that the factorization replicates across two very different targets/assay pipelines; a fresh exact-mechanism prior-art audit is still mandatory before an architecture freeze.
