# Validation record

Standalone migration revalidation (2026-09-21): editable installation now resolves
to the new repository's `src/interface_esm/`; all **18 tests passed in 3.29 seconds**
with `RUN_PRETRAINED=1`. No research architecture change was made during migration.
The reliability-aware extension in RESEARCH_DECISION.md remains a proposal.

Run date: 2026-09-21. Platform: Windows, CPU, Python 3.12.14,
PyTorch 2.14.0+cpu, fair-esm 2.0.0, pytest 9.1.1, NumPy 2.5.3.

## Executed checks

Editable installation via `python -m pip install -e ".[test]"` succeeded.
With `RUN_PRETRAINED=1`, `python -m pytest -q` completed:

**18 passed in 2.97 seconds** on the warmed local environment. The official
checkpoint had already been downloaded by the separate pretrained test run.
Timing is a local observation, not a training/inference benchmark.

Coverage includes zero-gate exact identity to upstream ESM-2; graph and relative
geometry sensitivity; common rigid-transform invariance; unchanged independent
target encoding; isolated-node identity; edge-order invariance; frozen-backbone
gradient checks; gate-first/message-next learning; hook cleanup on exceptions;
masking; invalid coordinates/duplicate edges; runnable baseline output contracts;
explicit failures for unconnected external baselines; and a common-neighbor
GAT/GATv2 ranking example. The checkpoint-backed test repeats identity, geometry
sensitivity, empty-interface identity and rigid-transform invariance on pretrained
`esm2_t6_8M_UR50D`, not just a random test model.

## Official-checkpoint smoke step

`python -m interface_esm.smoke --pretrained` ran one adapter optimization step
using fabricated coordinates and a four-residue artificial sequence:

| Observation | Value |
|---|---:|
| Adapter trainable parameters | 84,033 |
| Total model parameters | 7,596,507 |
| Initial maximum difference from base logits | 0.0 |
| Masked loss before step | 4.14001894 |
| Gate gradient | 0.03101498 |
| Gate after one step | -0.00100000 |
| Maximum logit change after step | 0.00060368 |
| Backbone received parameter gradients | No |

These values demonstrate executable wiring and gradient flow only. They are not
sequence-design accuracy, learned geometric recognition, improved affinity or
evidence of generalization. No real-data training or scientific benchmark was run.

## Remaining validation

GPU/mixed precision, batching, full external ESMC/ProteinMPNN runners, an official
PST reproduction, real-structure alignment/splits, multi-seed training and biological
evaluation are not covered. The MVP explicitly supports one unpadded complex per
forward and eager execution. Literature/repository claims were inspected but not
independently reproduced.
