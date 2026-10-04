# Dockground CA-ProteinMPNN pilot reproducibility — 2026-10-04

Authoritative hosted run: GitHub Actions `37224644116`, commit `dd498b73f2ca64f575f6f7f434c07b188f5292db`.

The run completed successfully after the first workflow attempt was rejected for a missing `fair-esm` test dependency. The successful run passed 23 focused tests before data acquisition, verified the pinned Dockground HTML snapshot, downloaded the complete Set 2 archive, extracted only the 20 score-blind queued complexes, verified the official CA-ProteinMPNN source/checkpoint hashes, froze physical pairs before scoring, and uploaded the result artifact.

## Frozen source/provenance

- Dockground HTML SHA256: `739454b1b4ce61578b7bf699d459b8ea6ae8c3e43b72e6b102a41407fe63767b`
- Dockground Set 2 archive SHA256: `aae9fcd72a6b27b907dca630d148e68622bceef1154326acdc1535bd4596087d`
- paired-pose manifest SHA256 from Actions: `68a64bfec616ea2c79528ffc8fd63a714b5b6bc88022d162d3b383e40344e011`
- official ProteinMPNN commit: `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`
- `protein_mpnn_utils.py` SHA256: `74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b`
- CA `v_48_020.pt` SHA256: `f28f40170e21858c5ff31ef50b6e63414ff76dc331b19f85aa8586a12031744a`

The first eight passing complexes were `4pj2`, `1wrd`, `1ycs`, `4gmj`, `4j4l`, `1jk9`, `2a5d`, and `3f1p`. Queue-rank 5 (`1he1`) was excluded before model scoring because no wrong pose passed the frozen geometry gates. Selected wrong-pose model indices were respectively `36, 92, 50, 37, 63, 82, 75, 77`.

## Independent local rerun

The same commit and complete archive were rerun locally from the same queue with the same official ProteinMPNN source/checkpoint. The local run selected exactly the same eight complexes, exactly the same wrong-pose model indices, exactly the same G+-defined design masks, and the exclusion/family-cluster files were byte-identical to Actions.

Numerical score agreement was within floating-point implementation tolerance. Across the eight complex rows, maximum absolute differences between hosted and local aggregate fields were below `8e-7`; the hosted across-complex mean `Delta_pose` was `-0.21844125934876502` and the local value was `-0.2184413056820631`.

The paired-pose manifest is not byte-identical because Kabsch/SVD floating-point values differ at very small precision across the hosted PyTorch 2.5.1 CPU runtime and the local PyTorch runtime. Discrete pose selection, masks, interface counts and scientific conclusions were unchanged. The hosted artifact is the canonical evidence copy committed here.

## Scope

This verifies reproducibility of the implemented CA-geometry intervention calculation. It does not convert the pilot into independent biological validation, does not establish binding affinity or design success, and does not authorize scoring the original reserved final holdout.
