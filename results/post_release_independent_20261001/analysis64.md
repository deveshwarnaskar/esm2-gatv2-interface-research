# Post-release 64-family independent confirmation

Raw JSON SHA-256: `711059eae7d4f6b56ffeea1157613d01fe6c3dc793ef98a3f4e2d9cabb518f5b`.
Manifest payload SHA-256: `6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b`.

All 64 distinct families and 201 fixed masked residues are present at identical positions in every seed and arm.
Family macro NLL is lower when reconstruction improves. Three training seeds are averaged before paired family bootstrap; intervals resample families, not training runs.

| Fixed model/ablation | Family macro NLL | Δ NLL vs frozen ESM-2 | 95% family interval |
|---|---:|---:|---:|
| Frozen ESM-2 8M | 2.701985 | 0 | — |
| intra | 2.719259 | +0.017274 | [-0.004163, +0.039317] |
| intra_source_cycle_175 | 2.712918 | +0.010934 | [-0.011186, +0.031560] |
| intra_wide | 2.712295 | +0.010310 | [-0.010480, +0.030510] |
| intra_wide_acute_cycle | 2.717703 | +0.015719 | [-0.004967, +0.036355] |
| joint | 2.712686 | +0.010701 | [-0.011854, +0.034039] |
| pose_wide | 2.699091 | -0.002893 | [-0.022663, +0.016703] |
| sequence_wide | 2.715943 | +0.013958 | [-0.005133, +0.033312] |

## Paired arm contrasts

| Left minus right (negative favors left) | Δ NLL | 95% family interval |
|---|---:|---:|
| intra_minus_intra_wide | +0.006964 | [+0.001142, +0.013480] |
| intra_minus_sequence_wide | +0.003316 | [-0.005486, +0.011868] |
| intra_wide_minus_intra_source_cycle_175 | -0.000623 | [-0.006660, +0.005296] |
| intra_wide_minus_intra_wide_acute_cycle | -0.005408 | [-0.010541, -0.000917] |
| intra_wide_minus_sequence_wide | -0.003647 | [-0.011848, +0.004009] |
| joint_minus_intra_wide | +0.000391 | [-0.005708, +0.006814] |
| joint_minus_pose_wide | +0.013594 | [-0.007216, +0.034434] |
| joint_minus_sequence_wide | -0.003257 | [-0.011024, +0.004733] |
| pose_wide_minus_intra_wide | -0.013204 | [-0.032584, +0.008101] |
| pose_wide_minus_sequence_wide | -0.016851 | [-0.035893, +0.003779] |

## Interpretation boundary

This is masked native-residue reconstruction in public post-release PDB complexes. It is not an assay of affinity, design success or physical wrong-pose recognition. The source-cycle control is nonphysical. Training used the reused 228/64 train-derived split; the original validation and final holdout were not evaluated. Multiple exploratory comparisons and family sampling uncertainty limit inference.
