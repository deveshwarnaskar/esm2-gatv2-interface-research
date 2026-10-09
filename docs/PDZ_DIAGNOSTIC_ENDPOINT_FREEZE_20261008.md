# PDZ diagnostic endpoint freeze — before aggregate outcome analysis

Parent source freeze: PDZ_MEASURED_CONTROL_DIAGNOSTIC_FREEZE_20261008.md, commit 53b66870ac0bbc9f46c27d65473272652ff7ecbd. The source schema was inspected; no correlation or prediction comparison was used to choose this endpoint.

Use the six precomputed original-background tables (two domains, two binding contexts plus abundance per domain) from the pinned public release. Use fitness_norm, a source-normalized growth/selection phenotype. It is not direct affinity or a free-energy measurement. Source thermodynamic-inferred energies are not the primary endpoint.

Verify byte pins. Infer each reference AA sequence only from source Nham_aa=0 rows; require consistency across that domain's three assays. Validate Nham_aa=1 and mutation annotation against the full AA sequence, with the unchanged terminal stop removed for sequence comparison. Exclude actual stop/indel rows, nonstandard substitutions, ambiguous identities and nonfinite fitness_norm. No threshold on sign, magnitude, p-value or standard error.

Primary join: exact AA substitution AND library block, retaining only a single unambiguous record per key in each assay. Do not average duplicate rows or merge blocks before reporting. Source original-background tables exclude the separately published background-rescued double-mutant measurements; do not silently substitute those tables.

Report each domain/block separately:
- raw and retained counts, missingness, duplicate/mapping failures;
- matched two-target observations and the subset also observed for abundance;
- Pearson and Spearman correlations of each target outcome and their difference (first listed context minus second) with measured abundance;
- 95% descriptive residue-position cluster-bootstrap intervals, 1000 resamples, numpy RNG seed 20261008. These are within-domain uncertainty intervals, not independent-family confidence intervals.

Also report the in-sample Pearson correlation after subtracting the least-squares abundance component from the observed target difference. This is an explicitly tautological algebraic comparator, not a fitted architecture, held-out prediction result, biological disentanglement, or novelty evidence.

Do not make pooled independent-family claims, select hyperparameters, generate/rank mutations or sequences, evaluate the original holdout, or replace any frozen V5/V6/V7 gate. One PDZ family remains one family. Protected-family and fixed-backbone structure eligibility remain pending separate verification.

Scientific interpretation: a residual association shows that raw assay differencing does not empirically yield an abundance-uncorrelated phenotype in this cohort. It cannot identify whether the association comes from assay nonlinearity, selection, genuine coupled effects or other confounding. A null association would not prove independence.
