# Independent ACST Hsp90 context-transfer and collaborative-filtering challenge

Status: FROZEN BEFORE ANY OUTER SCORING. No worldwide novelty claim. Protected original final holdout SEALED.

Own branch: `research/acst-fourth-family-cf-challenge-20261010`. Base V27 commit `f1218c38569d89c3c6b9065f70e09f0ec3fe211a`. All 54 initial remote heads were inspected and recorded in `results/acst_hsp90_cf_challenge_20261010/remote_heads_before_work.json`. V27/V28/V29 and every inherited result remain unchanged. Concurrent V29 novelty audit already classifies ACST as standard CF/ridge; no experiment can establish a new operator by renaming it. The concurrent fourth-system branch is not reproduced or modified here.

## Dataset search and admission

The provisional ubiquitin candidate was NOT frozen or scored. Mavor 2018 DOI `10.1242/bio.036103` publicly links `fraser-lab/PUBS`, but its pinned tree `5a6496d667fccdfc87b41678c7b8d93f12a75893` contains pipeline code and lookup pickle files, not a recovered multi-condition outcome table. The 2016 article endpoint also presented an access challenge. This is a retrieval limitation, not proof that the data do not exist or that the mechanism fails. No post-score dataset switch occurred.

Admitted independent family: yeast Hsp90/Hsp82, Flynn et al., *Comprehensive fitness maps of Hsp90 show widespread environmental dependence*, DOI https://doi.org/10.7554/eLife.53810; sequencing accession PRJNA593726. Source-authored selection coefficients are relative yeast growth effects. These are six genuine environments, NOT six molecular binding partners, affinity measurements, or de-novo binder outcomes.

Author-release source URLs and SHA256:

- https://cdn.elifesciences.org/articles/53810/elife-53810-fig1-data1-v2.xlsx — `8dcee7489a1b76e9dfc15f240e25bb4fde493e3bf4563d55119e10b4002ee8bf`, 4,855,349 bytes.
- https://cdn.elifesciences.org/articles/53810/elife-53810-fig2-data1-v2.xlsx — `dd7a1e6329a33833e3479eee994aba1078214714398e722c7cfdc0337fa80e2b`, 11,176,924 bytes.

Each file's first sheet `Selection coefficients` is used. Standard rep1 and rep2 are averaged only where BOTH are finite, yielding ONE Standard context. The other five contexts are Nitrogen Depletion, Salt, Ethanol, Diamide, and 37°C, in this exact source order. Counts sheets are not outcomes. Stops and synonymous substitutions are excluded. Keep canonical single substitutions at source positions 2–709, finite in all six contexts, then retain positions with exactly all 19 non-WT canonical alternatives and one consistent WT. Sort keys `(position, WT, alternative)` lexicographically. No outcome-strength threshold, source pooling, imputation, normalization, or replicate-as-partner substitution.

Frozen cohort: 9,880 substitutions, 520 complete positions, six contexts. SHA256 of Python `json.dumps(keys, separators=(',', ':')).encode()` is `f1e3d8f45930e236b3cdc4e4cd7269a5a922dd3c1064f4cecd998de410e93e5e`. Common finite substitutions before requiring complete panels: 13,112. Detailed QC and exact positions are committed in `data_admission.json`; duplicate IDs, byte-identical context profiles and exact affine profile copies are rejected. Source/hash/header/cohort/QC violation means ABORT, no fallback.

## Access and folds

Six leave-one-context-out outer folds. The five training context profiles are available completely. For each inner held-out training context, all operations are recomputed from the other four contexts. The outer target is unavailable to model selection and calibration selection.

Calibration: exactly one full position panel, 19 measurements. Select the position with the largest mean per-mutation variance across available sibling contexts, as V27 `rank_probe_groups`; ties resolve by ascending position. This rule sees source outcomes only. No outer outcome decides cohort or probe usefulness. Reveal ONLY those 19 target values to each predictor. Evaluate all remaining 519 positions/9,861 mutations. Support/query overlap must equal zero. All arms receive exactly the same sibling profiles, calibration panel, and query mutations. No target-query fitting, tuning, stopping, normalization, or candidate amendment.

## Frozen predictors and nested choice

Let X be siblings × mutations, mu be its column mean, R = X - mu. Let C denote calibration items and y_C the observed target support. All experts predict the full profile, and only query items are scored.

1. CONSENSUS: mu; zero target labels used.
2. NEAREST: choose sibling minimizing centered calibration MSE.
3. KNN: average the k nearest siblings; k in {2,3,5,10}, clipped to source count.
4. SOFTMAX: d_j = mean[(X_jC-mean(X_jC))-(y_C-mean(y_C))]^2; w=softmax(-tau*d), prediction=w^T X; tau in {0.1,1,10,100}.
5. FULL_RIDGE: w=(R_C R_C^T+lambda I)^(-1) R_C(y_C-mu_C); prediction=mu+w^T R; lambda in {0.01,0.1,1,10,100}.
6. ACST: nested selector over the unchanged `default_experts()` from pinned V27 (CONSENSUS, NEAREST, all KNN/SOFTMAX/FULL_RIDGE settings above).
7. SVD_CF: standard truncated-SVD collaborative-filtering fold-in. R=U Sigma V^T; Z_r=Sigma_r V_r^T=U_r^T R. Fit z=(Z_C Z_C^T+lambda I)^(-1)Z_C(y_C-mu_C), prediction=mu+z^T Z_r. Rank grid {1,2,3,FULL}; lambda grid above. FULL retains source span with eigenvalue tolerance max(max eigenvalue,1)*1e-12. This is a standard completion baseline, not an invented architecture.

Each restricted family and both overall selectors choose the candidate maximizing inner leave-one-context-out macro **within-position Spearman**, averaging positions and then contexts. Exact ties choose the earliest listed candidate. SVD order ranks {1,2,3,FULL}, penalties ascending. No PLM, structural predictor, learned embedding, or external measurements are used.

Full-span SVD fold-in and source-ridge are the same operator under an orthogonal change of coordinates: Z=U^T R, w=Uz; the coefficient norm is preserved and predictions coincide. We test this algebra numerically on synthetic data before scoring and report maximum discrepancy on each outer source/support fit. ACST neighborhood experts are standard memory-based user CF (contexts=users, mutations=items); softmax is a distance-kernel neighborhood estimator. Thus mechanism-level architecture novelty is already NONE regardless of empirical outcome.

## Frozen metrics and decision

Primary: per-context mean Spearman over the 519 query position panels of 19 mutants; then equal-weight mean of six contexts. Average ranks for ties; constant observed or predicted panels score ZERO and remain in the denominator. Secondary: whole-query Spearman, centered RMSE, within-position top1 accuracy and top3 overlap, whole-query top50 overlap. Stable ordering uses the frozen mutation order to resolve top-k ties. No secondary endpoint can rescue a failed primary gate.

Primary uncertainty: 20,000 paired context-cluster bootstrap draws of six held-out contexts with replacement, seed 20261010. Equal context weights; the SAME draws are used for every arm and paired difference. Percentile 95% CIs for every metric and the ACST–CONSENSUS, ACST–SVD_CF and SVD_CF–CONSENSUS differences. A secondary partner/context-stratified position bootstrap resamples 519 position panels WITHIN EACH named context, 2,000 repeats, seed 20261011; it estimates conditional within-context precision and does NOT replace the six-context primary uncertainty or gate.

Strict replication PASS requires ALL:

- source/cohort/QC and 19-support/9,861-query/zero-overlap invariants hold;
- primary ACST absolute lower 95% CI > 0;
- primary mean ACST–CONSENSUS >= 0.01;
- primary paired ACST–CONSENSUS lower 95% CI > 0;
- ACST strictly beats CONSENSUS in at least 5/6 held-out contexts.

Otherwise FAIL (or ABORT for QC/protocol violation), with every result preserved.

Separate empirical distinction gate: ACST–SVD_CF primary mean >= 0.01 AND paired lower CI > 0. Failure means no demonstrated performance distinction from standard completion. Even a pass cannot establish operator novelty because ACST's expert family consists of known operators.

Scope limits: contexts are not independent proteins or independent laboratories; nested outer folds share training data. Six-context bootstrap measures heterogeneity in this dataset, not universal generalization. No target structure, experimental binder success, or causal biological mechanism is measured.

## Execution and immutability

Preparation is independent from scoring:

```bash
PYTHONPATH=src python scripts/experiments/run_acst_hsp90_cf_challenge_20261010.py --cache /tmp/hsp90_source --output results/acst_hsp90_cf_challenge_20261010/data_admission.json --prepare-only
PYTHONPATH=src python scripts/experiments/run_acst_hsp90_cf_challenge_20261010.py --cache /tmp/hsp90_source --output results/acst_hsp90_cf_challenge_20261010/result.json --freeze-commit PUBLISHED_FREEZE_SHA
python -m pytest tests/test_collaborative_completion.py tests/test_acst_hsp90_challenge.py tests/test_acst.py -q
python -m pytest -q
```

The source reader, frozen runner, baseline, focused tests, admission manifest, initial branch-head snapshot, and this protocol must be committed/pushed BEFORE the scoring command. No post-outer code or threshold changes are allowed; if a scoring defect is found, record the abort and freeze a clearly labelled correction before recomputation rather than overwriting the original result. All results and verification are committed on the own branch only.
