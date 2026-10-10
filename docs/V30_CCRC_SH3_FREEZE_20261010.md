# V30 Covariance-Conditioned Residual Completion (CCRC) — frozen protocol — 2026-10-10

**STATUS: FROZEN BEFORE OUTER SCORING. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
Does a mutation-space conditional-covariance mechanism beat ACST under the exact same one-panel SH3 access regime?

## Mechanism
For each outer fold, compute the sibling-partner consensus `mu` over the six training partners and residual matrix `R = Y - mu`.

The held-out partner exposes exactly one complete 19-AA calibration panel at the training-only first anchor site. Let `X = R[:, calibration]` be the sibling residual signatures of those 19 calibration mutations. Fit a regularized multi-output map

`W = (X^T X + lambda I)^(-1) X^T R`

using sibling partners only. For the held-out partner calibration residual `e_cal = y_cal - mu_cal`, predict the entire partner-specific residual field as

`e_hat = gamma * e_cal W`

and output `mu + e_hat`.

This transfers across mutations through learned cross-mutation residual covariance; it does not choose or weight sibling partners directly.

## Frozen access regime
- Same 8 Myo3 SH3 partner contexts and same 58 sites as V23/V26.
- Same 4 outer folds, two held-out partners per fold.
- Same training-only six-anchor ordering rule used by V23/V26.
- Calibration budget: exactly one complete anchor panel = 19 held-out-partner measurements.
- Evaluation: same 52 non-anchor sites used in V23/V26; calibration and all six anchors are excluded from scoring.
- Protected project final holdout is not touched.

## Frozen candidate grid
CCRC only; no ACST fallback inside the V30 selector.

- `lambda ∈ {0.001, 0.01, 0.1, 1, 10, 100, 1000}`
- `gamma ∈ {0.25, 0.5, 1.0, 1.5, 2.0}`

Hyperparameters are selected independently per outer fold by leave-one-training-partner-out inner validation. Each inner split recomputes its own training-only anchors and consensus.

## Baselines
- ACST / `SIMPLE_SELECTOR` reproduced exactly from frozen V26 under the same calibration panel and same evaluation sites.
- Zero-target sibling consensus.

## Primary metric
Macro 19-AA panel Spearman over the same 52 evaluation sites per held-out partner.

## Frozen strict success gate
V30 is a strict architecture upgrade only if all are true:

1. CCRC positive bootstrap lower 95% bound > 0.
2. CCRC − ACST bootstrap lower 95% bound > 0.
3. CCRC beats ACST on at least 5 of 8 held-out partners.
4. Exact V26 ACST macro reproduction.
5. Exact V26 consensus reproduction.
6. Exactly 19 calibration measurements per held-out partner.
7. Zero calibration/evaluation overlap.
8. Protected final holdout remains sealed.

If any strict criterion fails, preserve the result and do not retune this checkpoint.

## Interpretation boundary
Even a PASS would not by itself establish worldwide novelty. Conditional covariance, Gaussian conditioning and multivariate ridge are known mathematical tools. A PASS would establish only that mutation-space residual completion is a stronger mechanism than ACST on this frozen protein-interaction regime; novelty would still require an exact biological-method prior-art audit.
