# V19 bZIP54 direct target-coupling gate — correction freeze — 2026-10-10

**Status: CORRECTED BEFORE FIT. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

This correction supersedes only the quantitative-loss/evaluation details of the preceding direct-gate freeze. No model has yet been fit under this gate.

## Prior-offset correction

For mutation , the full normalized-design log-odds are

.

The frozen structural-prior term is constant across the 54 alternative targets for a fixed mutation. It cancels from target-profile ranking, target-choice softmax, and cross-target differences, but it does **not** cancel from uncentered MSE against measured .

Therefore this gate explicitly evaluates the **target-dependent component** without numerically estimating ProteinMPNN. For each mutation panel, center both prediction and measurement across targets before the quantitative loss:

 and .

The quantitative loss is . The target-choice CE is unchanged because softmax is invariant to additive constants. Primary target-profile Spearman and top-target ranking are likewise unchanged. Descriptive RMSE is reported on these centered target profiles, not as an absolute mutation-effect RMSE.

## Target-independent control convention

Arm A is exactly target-independent, so its predicted target profile is constant. Its target-profile Spearman is mathematically undefined; for the preregistered control comparison it is assigned **0.0**, representing no target-ranking information. This convention is fixed before fitting and applies uniformly to every held-out bait.

## Representation implementation

The frozen representation remains outcome-free PCA/SVD to 32 site, 16 bait-global and 16 partner dimensions. If the full covariance eigensolver is unstable in this WSL runtime, use deterministic  randomized PCA with fixed seeds; do not substitute a random projection, supervised dimensionality reduction, or tune dimensions.

## Everything else unchanged

Cohort, six bait-held-out folds, architectures A/B/C/D, optimizer, 8 epochs, batch size, seed, target-choice weight, bootstrap count, advancement thresholds and stop rules remain exactly as in .
