# Trained ESM-2/GATv2 development comparison

All nine fixed runs completed. These are masked-residue reconstruction results, not mutation effects, binding affinity, de novo success or a novelty finding.

Frozen official ESM-2 8M, internal layer-3 adapters. 222 training / 62 development complexes drawn exclusively from the historical 292 TRAIN records; original validation and final test excluded. Eight incomplete backbone examples were excluded before fitting. No checkpoint or seed chosen using development outcomes.

Primary aggregation: 38 connected development components, averaged across seeds 7/17/27. Paired component bootstrap intervals are descriptive on reused historical training-source data.

| Method | NLL (lower better) | Delta vs ESM-2 | Paired 95% interval | Top-1 recovery |
|---|---:|---:|---|---:|
| ESM-2 | 2.673840 | 0 | reference | 0.1802 |
| distance_gatv2 | 2.671042 | -0.002798 | [-0.045903479970163745, 0.04050975201248428] | 0.1530 |
| oriented_gatv2 | 2.664749 | -0.009091 | [-0.04885419577534434, 0.034025991220048964] | 0.1597 |
| oriented_mean | 2.651918 | -0.021923 | [-0.06609512583815572, 0.022561287360581654] | 0.1713 |

## Mechanism controls

Target residue identities were randomly permuted relative to fixed contact geometry at evaluation; topology and contact degree remained fixed. This measures sensitivity to target identity/registration, not the complete validity of a physical alternative pose.

- distance_gatv2: native minus shuffled NLL -0.052550; interval [-0.09117896378911723, -0.017291917128608236].
- oriented_gatv2: native minus shuffled NLL -0.032678; interval [-0.0668947202202521, 0.002902513925443598].
- oriented_mean: native minus shuffled NLL -0.057888; interval [-0.10098800810892677, -0.01944620051927753].

## Interpretation

An improvement over plain ESM-2 alone is insufficient to attribute benefit specifically to GATv2 attention: inspect the orientation-aware mean control and the shuffled-target control. No broad state-of-the-art or exact-mechanism novelty claim is supported. Independent, task-matched evaluation remains necessary.

Forward verification: cached frozen target states produce exactly the same logits as the canonical InterfaceESM wrapper with a nonzero adapter gate; evaluated binder labels are masked before the forward; temporary hooks are removed. Source manifest split integrity checks pass.
