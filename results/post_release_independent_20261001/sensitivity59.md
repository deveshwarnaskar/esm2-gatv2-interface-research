# Score-blind domain-overlap sensitivity: 59 families

Original raw 64-family JSON SHA-256: `711059eae7d4f6b56ffeea1157613d01fe6c3dc793ef98a3f4e2d9cabb518f5b`.
Removed five predefined possible homolog families: rcsb_10VB, rcsb_8SE7, rcsb_8VSR, rcsb_9H1N, rcsb_9W3A.
All arms retain the same 188 native masked positions across 59 families. Lower NLL is better.
Intervals use 10,000 paired family bootstrap draws after seed averaging (Python RNG seed 2026).

| Fixed model | Family macro NLL | Δ vs ESM-2 | 95% family interval |
|---|---:|---:|---:|
| Frozen ESM-2 8M | 2.669586 | 0 | — |
| intra | 2.681828 | +0.012242 | [-0.009667, +0.033893] |
| intra_source_cycle_175 | 2.675209 | +0.005623 | [-0.016952, +0.027677] |
| intra_wide | 2.674528 | +0.004942 | [-0.016890, +0.025873] |
| intra_wide_acute_cycle | 2.679957 | +0.010371 | [-0.011635, +0.031718] |
| joint | 2.674437 | +0.004851 | [-0.019166, +0.028434] |
| pose_wide | 2.663388 | -0.006198 | [-0.025851, +0.013173] |
| sequence_wide | 2.677711 | +0.008125 | [-0.011877, +0.027770] |

## Paired arm contrasts

| Left minus right | Δ NLL | 95% family interval |
|---|---:|---:|
| intra_minus_intra_wide | +0.007301 | [+0.001560, +0.013324] |
| intra_minus_sequence_wide | +0.004118 | [-0.004620, +0.013016] |
| intra_wide_minus_intra_source_cycle_175 | -0.000681 | [-0.006900, +0.005212] |
| intra_wide_minus_intra_wide_acute_cycle | -0.005430 | [-0.010904, -0.000541] |
| intra_wide_minus_sequence_wide | -0.003183 | [-0.011033, +0.004677] |
| joint_minus_intra_wide | -0.000090 | [-0.006535, +0.006591] |
| joint_minus_pose_wide | +0.011049 | [-0.010496, +0.033166] |
| joint_minus_sequence_wide | -0.003273 | [-0.011054, +0.004739] |
| pose_wide_minus_intra_wide | -0.011140 | [-0.033298, +0.010566] |
| pose_wide_minus_sequence_wide | -0.014323 | [-0.036022, +0.006053] |

This filtered analysis is a score-blind sensitivity, not a new registered holdout. Residual remote homology and multiple comparisons remain possible. There is no affinity or physical pose-decoy endpoint.
