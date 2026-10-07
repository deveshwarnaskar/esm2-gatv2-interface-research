# PDZ cross-fitted scalar control diagnostic — exploratory freeze

This follows exposed descriptive PDZ results and is an exploratory secondary check, not independent confirmation. Preserve the source/endpoint freeze, original-background cohort, same-block matching and all failures.

Question: does correcting a target difference by a measured-abundance regression merely decorrelate the fitted observations, or does that relation transfer to held residue positions?

For every previously defined domain/block with at least five residue positions, run five folds grouped by residue position. Shuffle sorted unique positions with numpy RNG seed 20261008 separately in each block, then distribute positions cyclically across five folds. Hold all substitutions at a position together. A one-position block has no estimable position-transfer result and remains excluded from this secondary fitting only.

Fit on training positions only:
1. Intercept-only prediction of target difference.
2. Ordinary least-squares intercept plus independently measured abundance prediction of target difference.

No ridge/grid/tuning, no sequence or structure model, no missing-value imputation. Held-out abundance is a measured input used as an oracle diagnostic; it is not available to a sequence generator without a separate validated quality predictor.

Report all-fold out-of-fold MSE and Pearson/Spearman for the two scalar predictions, and residual-versus-abundance correlations after the abundance regression. Report aggregate fold counts and assignment hashes; do not output mutation rankings, sequences or per-mutation utilities. No family-generalized inference, no structure-gate relaxation, no holdout access.

Interpretation: predictive abundance dependence is a limitation of calling raw target differences intrinsically quality-free. Improvement does not prove quality is causal, and decorrelation does not demonstrate the proposed categorical projected architecture. Lack of improvement does not prove independence.
