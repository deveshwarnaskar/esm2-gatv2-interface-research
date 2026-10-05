# Fixed exploratory scores on 18 domain-aware families

Raw JSON SHA256: `8ea8bfe4224b229722e9ec6869760a5f67a1017d7794a29e8bfa9bdbf98f5f20`.
Manifest payload SHA256: `1a1e1007dd03d52e9a2ccfcf9ad79dbed98fa15c05aed9f20452485fcefb896c`.
All 18 distinct families and 57 identical masked residues are present in every arm and seed.
Lower family macro NLL is better. Three training seeds are averaged before paired family bootstrap; the 95% intervals resample families.

| Frozen model or arm | Family macro NLL | Δ vs frozen ESM-2 | 95% family interval |
|---|---:|---:|---:|
| Frozen ESM-2 8M | 2.700474 | 0 | — |
| intra | 2.707170 | +0.006696 | [-0.043343, +0.049539] |
| intra_source_cycle_175 | 2.714341 | +0.013868 | [-0.042127, +0.066452] |
| intra_wide | 2.709138 | +0.008665 | [-0.044312, +0.055533] |
| intra_wide_acute_cycle | 2.709753 | +0.009280 | [-0.041937, +0.055533] |
| joint | 2.707943 | +0.007470 | [-0.046648, +0.053516] |
| pose_wide | 2.687501 | -0.012973 | [-0.055273, +0.025309] |
| sequence_wide | 2.695991 | -0.004483 | [-0.052621, +0.038370] |

## Paired arm contrasts

| Left minus right; negative favors left | Δ NLL | 95% family interval |
|---|---:|---:|
| intra_minus_intra_wide | -0.001968 | [-0.013851, +0.010057] |
| intra_minus_sequence_wide | +0.011179 | [-0.000863, +0.022128] |
| intra_wide_minus_intra_source_cycle_175 | -0.005203 | [-0.016309, +0.005968] |
| intra_wide_minus_intra_wide_acute_cycle | -0.000615 | [-0.008487, +0.007840] |
| intra_wide_minus_sequence_wide | +0.013147 | [+0.002467, +0.024208] |
| joint_minus_intra_wide | -0.001195 | [-0.015610, +0.014165] |
| joint_minus_pose_wide | +0.020443 | [-0.017642, +0.056072] |
| joint_minus_sequence_wide | +0.011952 | [-0.003309, +0.027759] |
| pose_wide_minus_intra_wide | -0.021637 | [-0.067382, +0.023975] |
| pose_wide_minus_sequence_wide | -0.008490 | [-0.050882, +0.033733] |

## Interpretation boundary

This exploratory sample fell short of the prespecified 24-family curation target and has low power for small effects. It scores masked native-residue reconstruction, not physical wrong-pose discrimination, affinity or binder success. Public PDB structures may overlap unknown pretraining sources. The source-cycle arm is nonphysical. No model was selected on these 18 records. The original validation and final holdout were untouched.
