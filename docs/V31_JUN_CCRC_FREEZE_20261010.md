# V31 JUN/bZIP Covariance-Conditioned Residual Completion — frozen protocol — 2026-10-10

**STATUS: FROZEN BEFORE OUTER SCORING. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
V30 CCRC was numerically stronger than ACST on SH3 but missed strict paired superiority. V31 tests the same mutation-space covariance mechanism on the independent, data-rich JUN/bZIP network, where each outer fold has roughly 43 training partner contexts instead of only six.

## Frozen source and access regime
- Reuse the exact V24/V25 JUN sources and SHA-256 integrity checks.
- 52 physical bZIP partner contexts.
- 294 canonical JUN single-amino-acid mutation features complete across all 52 partners.
- Same deterministic six outer folds as V24/V25 (`target_index % 6`).
- Same training-only mutation-variance anchor selection rule.
- Exactly 12 target-specific calibration mutation measurements per held-out partner.
- The 12 calibration mutations are excluded from evaluation, leaving 282 scored mutations per held-out partner.
- Protected original final holdout remains sealed.

## V31 mechanism
For each outer fold, let `Y` be the training-partner by mutation matrix. Compute training consensus `mu` and residual matrix `R = Y - mu`. Let `A` be the 12 training-only calibration mutation indices.

Use `X = R[:, A]` and learn the regularized multi-output mutation-space residual map

`W = (X^T X + lambda I)^(-1) X^T R`.

For a held-out partner with measured calibration residual vector `e_A = y_A - mu_A`, predict

`y_hat = mu + gamma * e_A W`.

No held-out-partner unmeasured outcome is used in anchor selection, hyperparameter selection or fitting.

## Frozen V31 grid
Reuse the V30 grid exactly; no post-V30 expansion:
- `lambda ∈ {0.001, 0.01, 0.1, 1, 10, 100, 1000}`
- `gamma ∈ {0.25, 0.5, 1.0, 1.5, 2.0}`

Only CCRC variants compete inside the V31 selector. There is no ACST, LLRC or consensus fallback inside the CCRC selector.

Hyperparameters are chosen independently in each outer fold by leave-one-training-partner-out inner validation. Inner validation recomputes its own training-only anchors, consensus and covariance operator.

## Frozen matched baselines
Reproduce without modification:
1. V25 ACST / `SIMPLE_SELECTOR` under the identical 12-measurement access regime.
2. V24 LLRC under the identical 12-measurement access regime.
3. Zero-target sibling consensus.

Expected frozen reproduction values:
- ACST macro Spearman: `0.6152611201673314`.
- LLRC macro Spearman: `0.6159364592971084`.
- consensus macro Spearman: `0.6127009801504468`.

## Primary metric
Macro held-out-partner Spearman across the 282 unmeasured mutation features.

## Frozen strict V31 success gate
V31 is promoted only if every criterion passes:
1. CCRC bootstrap lower 95% bound > 0.
2. CCRC − ACST paired bootstrap lower 95% bound > 0.
3. CCRC − LLRC paired bootstrap lower 95% bound > 0.
4. CCRC beats ACST on at least 31/52 held-out partners.
5. CCRC beats LLRC on at least 31/52 held-out partners.
6. Exact V25 ACST macro reproduction.
7. Exact V24 LLRC macro reproduction.
8. Exact V24/V25 consensus macro reproduction.
9. Exactly 12 calibration measurements per target and zero calibration/evaluation overlap.
10. Source integrity/count checks pass and protected holdout remains sealed.

If any criterion fails, preserve V31 as a negative or partial result and do not retune this checkpoint.

## Interpretation boundary
A PASS would establish a stronger mutation-space residual-completion mechanism in a second family and under a data-rich partner regime. It would still not prove mathematical novelty: conditional covariance and multivariate ridge are established methods. Any eventual novelty claim would have to concern the protein interaction-context formulation, frozen low-shot protocol and cross-family evidence rather than the linear algebra itself.
