# Frozen successor pilot P0/geometry cache — 2026-10-05

Status: **binder-only baseline cache; no successor model was constructed or trained**.

`cache.json` contains the pinned full-backbone ProteinMPNN v_48_020 binder-only conditional log probabilities and frozen target/binder geometry needed by the bounded successor mechanism pilot. It contains 27 score-eligible examples: 20 training records and 7 development records across 26 frozen family components, with 447 frozen design residues in total.

SHA256 of `cache.json`: `d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17`.

The cache records training-config SHA256 `2f9920be375675a1f00d5ac48928b19dc6dd1d58050c2b3a0e65e7e0799dae77`, split-manifest SHA256 `af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8`, and Dockground queue SHA256 `53e0cd74f90cedae86350b1104bc233ef188fb26222600b39407f46b1301247b`.

ProteinMPNN source SHA256 is `74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b`; v_48_020 checkpoint SHA256 is `c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd`.

The cache's scope flags explicitly record `successor_model_constructed=false`, `successor_training_run=false`, `original_pr5_validation_used=false`, and `original_final_holdout_used=false`. It must not be interpreted as a successor development outcome, novelty result, affinity measurement, or binding-success result.
