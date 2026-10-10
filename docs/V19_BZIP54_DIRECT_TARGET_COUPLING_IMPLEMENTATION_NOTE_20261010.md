# V19 bZIP54 direct target-coupling implementation note — 2026-10-10

**Recorded before any model outcome was produced. Frozen statistical protocol unchanged.**

The first execution attempt did not reach fold fitting: it completed cohort loading (`4,717` complete mutation panels) but terminated during the tall-matrix site-embedding PCA computation, before any arm A/B/C/D result was emitted.

To remove that computational bottleneck without changing the frozen representation, the implementation now computes PCA by eigendecomposition of the centered covariance matrix `Z^T Z` instead of a full tall-matrix SVD of `Z`. These recover the same PCA right-singular subspace (up to sign / tied eigenspaces). The dimensions remain exactly frozen at site=32, bait-global=16, partner=16; no assay outcome, split, model, loss, optimization, threshold, or evaluation rule changed.

A deterministic component sign convention was added only for reproducibility. This implementation change was made before observing any predictive result.

A second execution still terminated inside the NumPy LAPACK eigendecomposition before entering fold 0; again no model arm produced any predictive outcome. The implementation was therefore switched to `torch.linalg.eigh` on the same centered covariance matrix. This is only a numerical backend change: the frozen PCA objective, dimensions, inputs, downstream models, losses, splits, and advancement criteria are unchanged. The change was recorded before any A/B/C/D result was observed.
