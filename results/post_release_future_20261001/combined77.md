# Post hoc 77-family sensitivity

This combines the 59-family shorter-domain sensitivity from the original 64 with all 18 locked future families. The two curation protocols differ. It is a descriptive check performed after both results were known, not a new preregistered experiment or a basis for model selection.

Three seeds were averaged per family. A seeded 2,000-resample percentile bootstrap resampled 77 families; endpoints use sorted indices 49 and 1949. Negative means lower NLL for the left arm.

| Paired contrast | Δ family macro NLL | 95% family interval |
|---|---:|---:|
| intra_wide minus baseline | +0.005812 | [-0.015015, +0.024726] |
| intra_source_cycle_175 minus baseline | +0.007550 | [-0.013785, +0.028050] |
| sequence_wide minus baseline | +0.005178 | [-0.013595, +0.022981] |
| pose_wide minus baseline | -0.007782 | [-0.025093, +0.010977] |
| intra_wide minus intra_source_cycle_175 | -0.001738 | [-0.007223, +0.003595] |
| pose_wide minus sequence_wide | -0.012959 | [-0.031662, +0.004424] |

The pooled sensitivity cannot establish a native fold or target pose mechanism. The 18-family score pass missed its requested 24-family target, and masked reconstruction does not test physical pose discrimination.
