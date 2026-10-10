# V19 bZIP54 direct target-coupling gate — correction freeze — 2026-10-10

**Status: CORRECTED BEFORE FIT. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

This correction supersedes only the quantitative-loss/evaluation details and numerical PCA solver of the preceding direct-gate freeze. No model has yet been fit under this gate.

## Prior-offset correction

For mutation `w -> m`, the full normalized-design log-odds are

`D_full(T) = [log P0_i(m|B)-log P0_i(w|B)] + [E_m(T)-E_w(T)]`.

The frozen structural-prior term is constant across the 54 alternative targets for a fixed mutation. It cancels from target-profile ranking, target-choice softmax, and cross-target differences, but it does **not** cancel from uncentered MSE against measured `dLFC`.

Therefore this gate explicitly evaluates the **target-dependent component** without numerically estimating ProteinMPNN. For each mutation panel, center both prediction and measurement across targets before the quantitative loss:

`D_c(T)=D(T)-mean_T D(T)` and `y_c(T)=y(T)-mean_T y(T)`.

The quantitative loss is `MSE(D_c,y_c)`. The target-choice CE is unchanged because softmax is invariant to additive constants. Primary target-profile Spearman and top-target ranking are likewise unchanged. Descriptive RMSE is reported on these centered target profiles, not as an absolute mutation-effect RMSE.

## Target-independent control convention

Arm A is exactly target-independent, so its predicted target profile is constant. Its target-profile Spearman is mathematically undefined; for the preregistered control comparison it is assigned **0.0**, representing no target-ranking information. This convention is fixed before fitting and applies uniformly to every held-out bait.

## Representation implementation

The frozen representation remains outcome-free PCA/SVD to 32 site, 16 bait-global and 16 partner dimensions. Full covariance eigendecomposition and `torch.pca_lowrank` both hard-crashed this WSL runtime before fold 0 and before any model fit. Therefore use a deterministic orthogonal-iteration approximation to PCA: fixed-seed Gaussian initialization followed by repeated multiplication by `Z^T Z` and modified Gram-Schmidt normalization. This uses no assay outcomes, preserves the frozen PCA dimensions, and is not a random projection. Fix 20 orthogonal-iteration steps and the same component sign convention before fitting. Do not tune dimensions or iteration count from assay results.

## Everything else unchanged

Cohort, six bait-held-out folds, architectures A/B/C/D, optimizer, 8 epochs, batch size, seed, target-choice weight, bootstrap count, advancement thresholds and stop rules remain exactly as in `V19_BZIP54_DIRECT_TARGET_COUPLING_GATE_FREEZE_20261010.md`.
## Deterministic source cache

Because Python gzip decompression of the 382 MB Table S1 archive repeatedly terminated the WSL process before representation construction, fitting may read a deterministic plain-TSV cache created from the pinned source with gzip -dc piped to awk, using exactly the already-frozen source-QC predicates and columns needed by the gate. The cache contains 1,478,847 filtered data rows plus one header; SHA256 8bb12fec433997db5bead5d6f6280ceeb403a2340c845db951f6230b27954864. The model result must containue to record the original pinned Table S1 SHA256 fc83694a9197a92f4335dce4819d866346d726dbffbc5cdf27693a26a44ac9c2 as source provenance and record the cache hash separately. The complete-panel count must reproduce 4,717 before any fit is accepted.
