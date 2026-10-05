# Successor V0 compute-eligibility gate — 2026-10-05

Status: **PASS_COMPUTE_ELIGIBILITY**. This is a score-blind compatibility audit, not a model result and not a novelty claim.

After the family-separated train/development split and the V0 implementation configuration were frozen, every split member was reconstructed from the pinned Dockground source bytes using the reviewed physical-curation path. No ProteinMPNN model was constructed and no model probability, loss, gradient, or checkpoint output was read.

## Result

- Frozen records audited: 27.
- Train records: 20.
- Development records: 7 across 6 family components.
- Eligible records: 27.
- Failed records: 0.

Every frozen binder design position has complete N/CA/C/O backbone atoms required by the full-backbone ProteinMPNN binder-only base. Native and wrong-pose targets retain the C-alpha coordinates required by the residual graph. Reconstructed source hashes, design positions and selected wrong-pose indices matched the frozen manifests.

## Provenance

- Frozen split manifest SHA256: `af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8`.
- Frozen full single-chain queue SHA256: `53e0cd74f90cedae86350b1104bc233ef188fb26222600b39407f46b1301247b`.
- Eligibility report SHA256: `cc17634d360d5f94ace3d3d3cedd2efdfdae655d7491cebc3b1e57a1449beffd`.

The gate was fail-closed: any missing backbone atom, source mismatch, design-mask mismatch or wrong-pose mismatch would have stopped V0 without backfill, split modification, threshold relaxation or base-model substitution.

The original PR #5 validation and final holdout remain outside this pilot. PR #5/#6 negative evidence remains preserved.
