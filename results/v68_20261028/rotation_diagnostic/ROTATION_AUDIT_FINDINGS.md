# V68 initial FIT-only rotation audit results (before V68 training)

Pre-registered: docs/V68_FROZEN_PROTOCOL_20261028.md, committed before any V68 run.
Source: scripts/v68_fit_only_rotation_audit_20261028.py.

The original GATv2 paper (Brody/Alon/Yahav ICLR 2022 arxiv:2105.14491v3) gives the dynamic attention form after linear projections and LeakyReLU. Our custom implementation broadly follows this *attention scoring* concept, but is not identical to optimized PyG GATv2Conv. See https://pytorch-geometric.readthedocs.io/en/latest/generated/torch_geometric.nn.conv.GATv2Conv.html.

The V65/V66 custom four-dimensional edge input consisted of **three absolute Cartesian directional components** of antigen CA relative to binder CA, plus distance. This direction depends on global coordinate axes. It is not SO(3)-rotation-invariant.

## Frozen-model test design

64 deterministic FIT complexes, two proper SO(3) rotations per example, old V66 frozen attention/mean checkpoints seeds 11,23,37,51 and V65 no-graph seed11. All 4 backbone coordinate atoms rotated together. The exact same pretrained FIT-only CMLM structural node vectors and native-hidden CMLM prior are held fixed; graph topology and physical distances unchanged. No gradient updates, VALIDATION or publisher TEST read.

| Seed | V66 GATv2 graph output mean L1 change | GATv2 changed interface predictions | Mean graph changed interface predictions |
|:---|---:|---:|---:|
| 11 | 0.016183 | 0.858% | 0.000% |
| 23 | 0.011600 | 0.677% | 0.000% |
| 37 | 0.012230 | 0.835% | 0.000% |
| 51 | 0.010763 | 0.648% | 0.000% |

Across seeds: GATv2 changed **0.754% of interface predictions** after pure coordinate-frame rotations. Mean probability change = 0.00030828; mean graph-output L1 change = 0.012694.

Both mean-aggregation graph models and the separately trained no-graph model were invariant to numerical precision (0 changed predictions) in this conditional test.

## Significance and repair

This directly demonstrates arbitrary global coordinate orientation can change V66 custom GATv2 predictions despite unchanged molecule. The effect is small on this FIT sample and does NOT explain all ~2.25 pp development VAL deficit. It cannot by itself establish the model is overfit or that a local-frame replacement improves unseen protein accuracy.

The V68 candidate re-expresses each antigen/binder CA edge vector in a local orthonormal binder N–CA–C frame, retaining 4-dimensional edge features and the GATv2 scoring pathway. FIT-only unit tests ensure no-neighbor zero behavior, deterministic rotation-consistency, complete four-atom local-frame geometry, and proper multineighbor attention gradients. Model training and separate development evaluation are governed by the fixed protocol.

The original publisher TEST remains sealed and was never accessed.
