# Sequential experimental-survival factorization gate — freeze — 2026-10-09

**Status: FROZEN BEFORE THIS MODEL COMPARISON. Novelty claim: NONE. Protected project validation/final holdout remain SEALED.**

## Motivation

The 2023 de novo-binder literature already distinguishes fold/monomer failure from interface failure, and the 2026 Bits-to-Binders CD20 dataset exposes an experimental sequence of gates rather than only a final success label. Multi-stage filtering and multiobjective rewards are established prior art. The unresolved mechanism question here is narrower: **does fitting the experimental process as conditional survival through its observed gates generalize better across independent design teams than directly fitting final enrichment with equal trainable capacity?**

A positive result would only justify an exact prior-art audit of a future failure-factorized inverse-folding architecture. It is not itself a novelty claim.

## Frozen source and labels

Use public `kosonocky/bits-to-binders` `data/12k_all_results.csv`. The repository defines:

- `leah_12k_detected = notna(leah_12k_2fold_threshold)`;
- `leah_12k_isup = (leah_12k_2fold_threshold == "Up")`.

Treat `detected` as the first experimental recovery/detection gate, without renaming it as a direct biochemical expression measurement. Treat `isup` as the final CD20-specific enrichment endpoint for this diagnostic.

For the factorized arm:

`P(Up | sequence) = P(Detected | sequence) * P(Up | Detected, sequence)`.

The second head is fit only on the at-risk (`Detected=True`) rows. Non-detected rows are not relabeled as failed enrichment examples for that conditional head.

## Frozen representation

Use sequence-only deterministic descriptors so this test measures the factorization rather than a large pretrained encoder:

- 20 canonical amino-acid fractions;
- normalized sequence length;
- K+E fraction;
- D+E fraction;
- K+R fraction;
- hydrophobic fraction `AVILMFWY`;
- aromatic fraction `FWY`;
- glycine fraction;
- proline fraction;
- cysteine fraction.

Features are standardized using training teams only.

## Frozen evaluation

Leave one submitting `team` out at a time. Teams with fewer than 20 source rows are excluded by count only. No team is removed based on enrichment rate.

Compare:

- **A direct-linear:** one logistic final-enrichment model;
- **B direct-capacity control:** a direct final-enrichment MLP with 2 tanh hidden units, chosen to approximately match the parameter budget of two logistic heads;
- **C sequential-survival:** one logistic detection head plus one logistic conditional-enrichment head, final probability equal to their product.

All models use deterministic full-batch optimization with seed 20261009, unweighted binary cross-entropy, weight decay `1e-3`, 2,000 fixed Adam steps, learning rate `0.01`; no held-out-team tuning.

Primary metric: final `isup` binary log loss, averaged within held-out team then macro-averaged equally over teams. Secondary: pooled row log loss and ROC-AUC where defined.

Use a deterministic 20,000 bootstrap over held-out teams for `C-B` target-team log-loss differences, seed 20261009.

## Advancement rule

Advance the factorization hypothesis only if:

1. C has lower team-macro final-enrichment log loss than B;
2. the team-bootstrap 95% interval for `C-B` is entirely below zero;
3. C is also lower than A;
4. the gain is not produced solely by one team: at least 60% of held-out teams have `C-B < 0`.

Failure means: preserve the result and do not build a sequential-hazard inverse-folding architecture from this evidence. Passing still requires a fresh exact-mechanism prior-art audit and an independent target-level dataset before any architecture is called novel.
