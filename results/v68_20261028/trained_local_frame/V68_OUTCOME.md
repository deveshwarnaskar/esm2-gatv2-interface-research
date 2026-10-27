# V68 rotation-consistent graph training outcome (2026-10-28)

## Pre-registered hypothesis and execution

Preregisration before analysis: docs/V68_FROZEN_PROTOCOL_20261028.md. Original V65/V66/V67 results preserved unchanged.
Only graph-edge direction representation changed: global Cartesian unit vector -> direction in binder N–CA–C local orthonormal frame, keeping distance and edge count; the previous V66 zero-neighbor mask remains.
Official GATv2 dynamic-attention score pattern retained; this is a custom, single-head bipartite graph operator, not a complete plug-and-play PyTorch Geometric GATv2Conv layer.
Original FIT-only rotation audit confirmed small but nonzero prediction changes under global rotation. The local frame synthetic and all-FIT geometry tests passed before training.
Only 935 original FIT complexes were mounted on Kaggle. Four seeds 11/23/37/51, 4 epochs x 935 FIT; source model, notebook and frozen validation evaluator committed before execution. No VALIDATION/TEST during training.
Kaggle job: https://www.kaggle.com/code/deveshwarnaskar/v68-binder-local-frame-gatv2-control-20261028

## Frozen native-AA contact recovery on 128 reused development VALIDATION complexes

| Seed | V68 binder-local GATv2 | V66 global XYZ GATv2 | V66 mean | V65 no graph |
|:--|--:|--:|--:|--:|
| 11 | 56.192% | 56.890% | 56.037% | 59.575% |
| 23 | 56.247% | 57.180% | 57.137% | 59.155% |
| 37 | 57.215% | 57.173% | 57.845% | 59.517% |
| 51 | 58.504% | 57.835% | 57.117% | 59.812% |

### Exact predeclared paired differences (four-seed means)

- local_minus_original_gat: **-0.230 percentage points**, 2/4 seeds positive; each seed pp [-0.698, -0.933, +0.041, +0.669]
- local_minus_mean: **+0.005 percentage points**, 2/4 seeds positive; each seed pp [+0.155, -0.890, -0.631, +1.387]
- local_minus_no_graph: **-2.476 percentage points**, 0/4 seeds positive; each seed pp [-3.383, -2.908, -2.303, -1.308]

V68 attention-specific exploratory gate: **FAIL**.

## Limits

Results use a development validation panel already repeatedly seen during V65-V67; positive results would still require fresh independently frozen confirmation.
Pretrained CMLM already consumes native solved complex geometry and antigen sequence. Sequence recovery is not physical binding affinity, new binder activity, actual de novo validity, or novel method proof.
The model is single-head, one-direction interchain message passing with frozen structural node embeddings. A rotation-invariance repair does not make it identical to full standard GATv2Conv or a physically equivariant 3D GNN.
The original publisher TEST partition remains encrypted, sealed and untouched.

## Evidence

Four PyTorch adapter checkpoints; FIT training report; exact Kaggle log; frozen VAL report with family bootstrap; all 128 per-complex metrics; SHA256 manifest. Original V65/V66 negative evidence remains intact.
