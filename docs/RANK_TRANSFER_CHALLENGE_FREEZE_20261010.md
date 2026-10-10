# Calibrated rank aggregation — performance-only development challenge

Status: frozen before this operator's outer scoring. Own separate branch:
`research/independent-rank-transfer-challenge-20261010`, parent
`a5560935c73fbfe6b854845b91726a4a09f05763`. All remote heads inspected.
No V27/V28/V29/V49 or other concurrent branch is modified. PR #5/#6, V8,
all positive/negative checkpoints and the original sealed final holdout are preserved.

## Evidence and collision decision BEFORE scoring

The user authorizes improvement with established methods; no new mathematical
architecture claim is sought. Exact operator novelty is rejected before scoring.

| Evidence/prior art | Relevance and boundary |
|---|---|
| MAVE-NN, Genome Biology 2022, DOI https://doi.org/10.1186/s13059-022-02661-7 | Experimental readouts can confound latent effects through nonlinearities/noise. This does NOT prove nonlinear distortion causes our JUN/SH3 failures. Single-mutant data alone do not identify arbitrary latent measurement maps; we do not fit one. |
| FSFP, Nat Commun 2024, DOI https://doi.org/10.1038/s41467-024-49798-6 | Learning-to-rank already targets ordinal fitness prediction. No few-shot ranking novelty. |
| RankAggreg, BMC Bioinformatics 2009, DOI https://doi.org/10.1186/1471-2105-10-62 | Weighted/average-rank aggregation and Borda are established operators. Our score fusion is weighted Borda. |
| ESMRank preprint, DOI https://doi.org/10.64898/2026.02.26.708185 | Rank alignment and reciprocal rank fusion already combine overlapping heterogeneous mutation assays. This is strong domain-level collision, not a head-to-head comparison or exact identity with its neural estimator. |
| Pro-Maya 2011, DOI https://doi.org/10.1093/bioinformatics/btr576; V29/V47 | Sparse mutation calibration and collaborative filtering are established. Softmax calibration remains neighborhood CF. |
| V39 JUN result | Better magnitude error came with worse ranking. This motivates a ranking-first challenger; V39 is not retuned or rerun. |

Hypothesis: source-specific scales can dominate score averaging; source ordinal
fusion may improve ranking under exactly the same experimental access. This
is a testable hypothesis, not an established biological failure mechanism.
All prior JUN/SH3 development outcomes are already known. No claim of fresh
blinded confirmation is permitted. No pathogenic or toxin dataset is run.

## Exact standard mechanism

For source s and evaluation-relevant rank group G (all 294 common JUN mutations,
or the 19 alternatives at each SH3 position):

`u_s(m) = (average_rank_G(Y_s(m)) - 0.5) / |G|`.

For calibration C, use ranks within C ONLY:

`r_s(c) = (average_rank_C(Y_s(c))-0.5)/|C|`,
`r_h(c) = (average_rank_C(y_h(c))-0.5)/|C|`,
`d_s = mean_C[(r_s(c)-r_h(c))^2]`,
`w_s = softmax_s(-d_s/tau-beta*Dseq(h,s))`,
`q_h(m) = sum_s w_s*u_s(m)`.

Average ties; a constant row has rank 0.5. Dseq is unchanged normalized
Levenshtein metadata from each separately pinned source. Given source-only
rank groups, strictly increasing transformations of individual source scores
and target calibration preserve rank/rank predictions. Such invariance can
discard genuine information; it does not guarantee improvement.

q is dimensionless ordinal utility, NOT predicted Kd/ddG or native assay units.
It can be passed to the existing standard 20-AA probability tilt ONLY if all
20 entries including WT are explicitly supplied. Historical 19-AA panels
do not validate this coupling. No WT imputation or probability success claim.

## Frozen data and access

JUN: exact workbook SHA256 `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`,
partner-table SHA256 `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.
52 partners, 294 mutations, original six idx%6 outer folds, original source-only
variance selection of 12 calibration mutations, 282 disjoint queries. No
change to source loader, float32 conversion, cohort, assay endpoint or anchors.
DOI https://doi.org/10.1038/s41467-024-53195-4; GEO GSE245326.

SH3: unchanged eight author DMS blobs and SHA256 manifest from
`Landrylab/Dibyachintan_et_al_2024@f6fbf472f0a23708d8771f00e1d1e17a5247107a`,
DOI https://doi.org/10.1038/s41467-025-56597-0; PRJNA1079703.
Use the independently pinned canonical sequence TSV SHA256
`3c2d8f59c9304b1821cd3b67ef7821fd80077ab68d4833531a2f7cff645ba7f3`, NOT the
unrecovered original TSV. Original byte-identical-metadata attempt stays blocked.
Same four folds: (Aim21,Lsb3), (Arc18,Osh2), (Bbc1,Pan1), (Bzz1,Srv2).
58 positions x 19, six source-only high-variance sites excluded from queries;
first site supplies 19 calibration values, remaining 52 positions supply 988
query mutations. Explicitly preserve this independently pinned-source scope.

Inner leave-one-training-partner-out validation recomputes anchors from inner
sources only. Target query values are absent from predictor APIs. Outer target
calibration ranks are computed from the permitted support only. No choice of
model/settings/anchors/stopping uses outer outcomes.

## Frozen candidates and attribution controls

PRIMARY challenger is **RANK_BOTH**; no post-score switching of identity.
- RANK_BOTH: rank calibration and rank aggregation.
- RANK_DISTANCE: rank calibration, raw aggregation (diagnostic).
- RANK_AGGREGATION: raw calibration, rank aggregation (diagnostic).
- SACT_RAW: raw calibration and raw aggregation, exact original comparator.
- MATCHED_NO_SEQUENCE: original raw/raw beta=0.
- RANK_BOTH_NO_SEQUENCE: rank/rank beta=0 (diagnostic).
- BORDA_CONSENSUS: uniform source rank mean, zero target measurements.
- CONSENSUS: original uniform raw score mean.
- SIMPLE_SELECTOR: exact original train-only choices; JUN pinned V31 ACST
  choices; SH3 unchanged V26 train-only selector.

Raw-distance tau grid `{0.1,1,10,100}`. Rank-distance tau grid
`{0.001,0.01,0.1,1}` chosen BEFORE scores for bounded percentile-MSE units.
Both full arms use beta `{0,0.5,1,2,4,8,16}` (28 settings per arm).
No-sequence arms use the same distance-specific tau grid at beta=0.
One independent inner choice per arm per outer fold maximizes its dataset's
primary ranking metric. Candidate order: tau ascending, then beta ascending;
first candidate wins exact ties. No neural fitting, MPNN or structure run.

## Metrics, uncertainty and ALL required gates

JUN primary: query-landscape Spearman then equal mean over 52 partners.
SH3 primary: 19-AA position-panel Spearman, then mean over 52 positions,
then equal mean over eight partners. Constant observed/predicted ranks score
zero. Do not compare the absolute JUN/SH3 values as the same task.
Secondary JUN: original top10 overlap and percentile-rank RMSE (dimensionless).
Secondary SH3: original top1/top3 semantics. Do not report rank utilities as
physical score RMSE. No secondary improvement rescues a failed primary gate.

20,000 paired PARTNER bootstrap resamples; seed 20261010; percentile 95% CI.
All position panels remain together within each resampled SH3 partner.
Descriptive CIs/contrasts for every arm; only following prespecified gates promote:

JUN PASS requires ALL:
1. RANK_BOTH absolute Spearman lower CI >0.
2. RANK_BOTH minus exact SACT_RAW mean >=0.005 AND lower CI >0.
3. At least 31/52 strict partner wins against SACT_RAW.
4. Top10 overlap >= SACT_RAW top10 minus 0.02 (mean guardrail).

SH3 protection PASS requires ALL:
1. RANK_BOTH absolute Spearman lower CI >0.
2. RANK_BOTH minus strongest matched raw/no-sequence control lower CI >-0.01
   (predeclared noninferiority margin, NOT superiority).
3. Top1 >= matched raw/no-sequence top1 minus 0.02 (mean guardrail).

Overall development-upgrade PASS requires BOTH family gates plus all integrity
checks. Secondary or attribution arms cannot be promoted by cherry-picking.
JUN/SH3 raw SACT, raw/no-sequence, simple selector and consensus macro
Spearman must reproduce existing results within 1e-12. Baseline mismatch means
REPRODUCTION_ABORT; source/cohort/access defect means ABORT. All outcomes retained.
A PASS supports a development upgrade with SH3 noninferiority, not worldwide
novelty, fresh-family superiority, or de-novo experimental success.

## Freeze and stop

Commit/push runner, operator, tests, this protocol and source/implementation
manifest BEFORE outer scoring. Fetch remote frozen files back and verify hashes.
Runner requires that pushed freeze commit and verification record; refuses to
overwrite results. No implementation/grid/metric/threshold change after scores.
Run focused and full repository tests after implementation. Commit every result,
failure/abort and a handoff. Protected final holdout remains SEALED.
