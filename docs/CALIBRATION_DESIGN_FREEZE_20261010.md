# Source-only calibration design challenge — frozen before new outer scoring

Date: 2026-10-10. Own branch: `research/independent-rank-transfer-challenge-20261010`.
Parent: `2ae86bc01a634c44d012804fcd6e4285ad7a9d0d` (failed rank-transfer challenge preserved).
Scope: benign yeast Myo3 SH3 public mutation landscapes. This is a separately
registered development challenge using an already analyzed family, not a fresh
independent confirmation. No original protected holdout is opened. No concurrent
branch or prior result is modified.

## Mechanism and non-novelty

The current fixed support uses 19 substitutions at one position. Six source-only
variance-selected positions were already excluded from query evaluation. We test
choosing 19 measurements from all six positions (114 candidates). Budget and the
52 query positions remain exactly unchanged. The only primary change is **which
target measurements are acquired**, not a neural architecture, post-hoc filter,
IPA/transformer modification, or sequence feature.

For complete source landscapes X, pool P and m in P:

    R_m = X[:,m] - mean_source(X[:,m])
    g = sqrt(mean_{m in P} ||R_m||^2)
    v_m = R_m / g
    A(C) = I + sum_{m in C} v_m v_m^T
    m_next = argmax_{m in P\C} log(1 + v_m^T A(C)^(-1) v_m)

Start C empty and acquire exactly 19 distinct mutations greedily. Ties use
ascending global mutation index. The identity regularizer is fixed to 1 after
the global scale normalization. No per-column norm normalization is allowed.
The all-zero residual case uses ascending pool indices. Inverse updates use
Sherman–Morrison. This is the standard D-optimal log determinant information
volume surrogate for linear coefficients; it does not guarantee optimal
calibration for Spearman ranking or noisy SH3 assays.

After support selection, the unchanged raw/no-sequence transfer operator is:

    d_s = mean_{m in C} (X[s,m] - y_target[m])^2
    w_s = exp(-d_s/tau) / sum_r exp(-d_r/tau)
    prediction_m = sum_s w_s X[s,m]

Only target support labels enter this operator. Target query outcomes enter the
evaluation function only. The design API accepts no target outcomes. β is fixed
to zero; no sequence prior or new target embedding is introduced.

### Prior-art collision audit

| Component | Prior art | Claim permitted |
|---|---|---|
| D-optimal design/Fisher information | Pauwels, Lajaunie & Vert, BMC Systems Biology 2014, DOI [10.1186/s12918-014-0102-6](https://doi.org/10.1186/s12918-014-0102-6) | Established operator, no novelty |
| Greedy information-based measurement selection | Krause, Singh & Guestrin, [JMLR 9:235–284 (2008)](https://jmlr.org/papers/v9/krause08a.html) | Established mathematical territory; their GP mutual-information objective is not claimed identical to this linear logdet surrogate |
| Source-conditioned mutation prediction/collaborative filtering | Pro-Maya 2011, DOI [10.1093/bioinformatics/btr576](https://doi.org/10.1093/bioinformatics/btr576); ACST/LLRC controls already in this repository | No novel recommender/transfer operator |
| Sparse target calibration | FSFP, DOI [10.1038/s41467-024-49798-6](https://doi.org/10.1038/s41467-024-49798-6) and existing ACST protocols | No generic few-shot novelty |
| Weighted rank integration | ESMRank, DOI [10.64898/2026.02.26.708185](https://doi.org/10.64898/2026.02.26.708185); prior rank challenge | Existing stronger numeric comparator must remain visible |

The exact SH3 pool/budget conjunction is not asserted novel. We reject mechanism
novelty **before training**. An empirical gain would establish a development
measurement-selection improvement only. It cannot be used to claim a newly
validated de-novo binder architecture or laboratory success.

## Immutable public data and geometry

Source publication: DOI [10.1038/s41467-025-56597-0](https://doi.org/10.1038/s41467-025-56597-0),
raw-read accession PRJNA1079703. Author processed data:
[Landrylab/Dibyachintan_et_al_2024](https://github.com/Landrylab/Dibyachintan_et_al_2024/tree/f6fbf472f0a23708d8771f00e1d1e17a5247107a/datasets/dms_functional_score),
immutable source commit `f6fbf472f0a23708d8771f00e1d1e17a5247107a`.
Eight individual processed-file URLs, sizes and SHA256 hashes are inherited
verbatim from `research/exact_sact_sh3_20261010/dms_source_hashes.json` and copied
into this experiment's `data_admission.json` before scoring.

Partners: Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2. Four fixed outer pairs:
(Aim21,Lsb3), (Arc18,Osh2), (Bbc1,Pan1), (Bzz1,Srv2). Train on the other six complete
landscapes. Common cohort: 58 complete positions × 19 non-WT amino acids = 1102
mutations. As before, select six anchors by descending source-only position
variance; query the remaining 52 complete positions = 988 mutations per partner.

All three supports must contain exactly 19 unique mutations from those six
anchors and remain disjoint from all query mutations. The original one-anchor
support and every query index must exactly match the prior rank-challenge access
record. Mutation indices and actual support selections for each fold are frozen
in `data_admission.json` before scoring. Independently recovered sequence SHA256
`3c2d8f59c9304b1821cd3b67ef7821fd80077ab68d4833531a2f7cff645ba7f3`
is inherited from the exact SH3 audit; the unrecovered historical sequence hash
remains unrecovered. β=0 makes sequence metadata non-operational here.

## Models, validation and controls

Primary: DOPT_RAW_BETA0, exactly the greedy source-only support rule above.

Matched control: FIXED_RAW_BETA0, original 19-substitution first-anchor support.
Expected macro rho: 0.7705128205128204. Its per-partner Spearman/top1/top3 and
selected outer-fold tau must match the pinned prior report to tolerance 1e-12.

Diagnostic: SPREAD_RAW_BETA0. For each of the six ordered source anchors, sort its
19 substitutions by descending across-source variance, ties ascending global
mutation index; take round-robin over positions until 19 acquisitions. Thus
anchor one contributes four, each other anchor three. This is not an alternative
postscore primary or rescue mechanism.

Every arm independently selects tau in ascending grid {0.1,1,10,100} using
leave-one-source-partner-out inner validation within the six training partners.
Recompute anchors, support design and query cohort using only the remaining five
inner sources. Inner objective: mean within-position Spearman across all inner
held partners and all eligible positions. First candidate wins exact ties.
No outer partner is used in hyperparameter/design selection. No tuning after
outer scores. No design regularizer search, budget search, sequence beta search,
or additional arm after scoring is permitted by this protocol.

Additional same-query reference rows are copied, without model retraining, from
the prior immutable report: RANK_BOTH_PRIOR rho 0.774384278002699,
SIMPLE_SELECTOR_PRIOR rho 0.7661099865047234 and CONSENSUS_PRIOR rho
0.7576501349527665. The entire prior report is hash pinned. Its outcomes are
already known and do not enter design or tau selection. The rank comparator
uses the same budget but different support locations, so comparison tests the
whole acquisition-plus-prediction protocol, not an isolated predictor effect.

## Frozen evaluation and strict gate

Primary metric: average-tie Spearman within each 19-AA position, constant panel
mapped to zero, averaged equally across 52 positions and then eight partners.
Top1: whether predicted best amino acid equals measured best. Top3: whether the
measured best is among the three predicted choices (not top-three set overlap).
Bootstrap: 20,000 paired resamples of the **eight partner means**, seed 20261010,
percentile 95% interval; keep all 52 panels nested within each partner. Intervals
with only eight partners are limited development evidence, not a population
guarantee or multiplicity-adjusted discovery claim.

Formal PASS requires every condition:

1. DOPT absolute Spearman lower 95% CI > 0.
2. DOPT−FIXED mean gain >= 0.005 AND paired lower 95% CI > 0.
3. DOPT beats FIXED on at least 5/8 partners.
4. DOPT−RANK_BOTH_PRIOR paired lower 95% CI > 0 AND at least 5/8 partner wins.
5. DOPT mean top1 is at least FIXED mean top1 minus 0.02.
6. Source/code pins, exact unchanged query cohort, 19-label support disjointness,
   per-partner baseline reproduction, and fixed inner tau reproduction all pass.

Any failing metric gives formal FAIL. QC/provenance/baseline failure gives ABORT,
which must be committed. A diagnostic spread success cannot overturn a primary
DOPT failure. All results, source supports, selections, contrasts, CIs and
negative findings are committed. This freeze must be committed/pushed and its
code/dependency blob identities verified before scoring. Run focused tests and
the full repository test suite after implementation.

## Reproduction

Use the existing pinned SH3 source directory and Python with NumPy/SciPy and the
repository dependencies. First prepare without scores:

    python research/calibration_design_20261010/run.py --sh3-dir /path/to/sh3 --prepare-only --output research/calibration_design_20261010/data_admission.json

Push freeze, write actual remote verification with freeze commit and `passed`
true, then score exactly once:

    python research/calibration_design_20261010/run.py --sh3-dir /path/to/sh3 --freeze-commit PUSHED_SHA --output results/calibration_design_20261010/result.json

Output overwrite is refused. The earlier failed rank report and all historical
branches/checkpoints remain intact. No protected final holdout is used.
