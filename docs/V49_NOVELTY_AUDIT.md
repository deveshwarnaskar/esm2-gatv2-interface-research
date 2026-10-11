# V49 RA-SACT exact-mechanism novelty audit

**Audit date:** 2026-10-11  
**Decision:** `NARROW_ACCESS_REGIME_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`.

Generic ingredients of V49 are established. The manuscript contribution must be framed around the complete access regime, the source-only reliability/fallback policy, and controlled cross-regime evidence—not invention of KNN, softmax weighting, sequence similarity, few-shot learning, multi-task learning, mixture-of-experts, or matrix completion.

## Exact problem

V49 combines matched sibling-context mutation landscapes for one mutable object with a small calibration panel from an unseen context. Source/training information only decides whether a partner-sequence cue is reliable. Sequence-aware transfer is admitted only when both a source-only reliability test and source-only predictive comparison support it; otherwise V49 returns the matched experimental-only predictor exactly. Target evaluation outcomes remain isolated from gating and model selection.

The core development examples are full proteins (JUN/bZIP and MYO3 SH3). The independent cyclin/SCAPER confirmation uses a short docking motif and is therefore orthogonal policy evidence rather than identical-domain replication.

## Definitely established prior art

Do not claim V49 invented:

- few-shot protein-fitness prediction;
- support/query or in-context protein prediction;
- meta-learning across DMS tasks;
- multi-assay or multi-partner modeling;
- multi-source DMS transfer;
- collaborative filtering / matrix completion;
- KNN, ridge, softmax weighting or kernel transfer;
- sequence-similarity priors;
- PLM/ESM mutation features;
- mixture-of-experts/gating;
- target-aware source selection;
- negative-transfer avoidance.

## Closest neighboring work checked

- **ProteinNPT:** close label-scarce/non-parametric neighbor; no exact V49 access/policy collision identified.
- **METALIC:** establishes support/query meta-learning for protein fitness; different direct sibling-landscape transfer regime.
- **PRIMO:** establishes few-shot unseen-assay adaptation; no exact source-only reliability + exact fallback formulation identified.
- **SynFit:** close same-protein/multi-objective neighbor; different held-out-context access regime.
- **multi-source DMS transfer:** establishes cross-dataset transfer; sources are not the same matched sibling-context geometry.
- **FSFP:** establishes adaptation from tens of labels; PLM adaptation rather than measured sibling-landscape transfer.
- **Pro-Maya/collaborative-filtering line:** establishes collaborative filtering as old prior art; different access regime.
- **modern PPI mutation predictors:** establish supervised/multitask interaction-effect prediction; different training and evaluation protocol.

## Potentially distinctive operational combination

- matched sibling-context response landscapes for one mutable object;
- sparse calibration from a wholly unseen context;
- partner-sequence distance as an auxiliary transfer cue;
- response-landscape similarity estimated only from source contexts;
- source-only reliability test for sequence eligibility;
- second source-only comparison requiring SACT to beat ACST;
- exact experimental-only fallback when sequence transfer is rejected;
- strict outer-score isolation.

This is an **access-regime and policy formulation**, not a new mathematical primitive.

## Evidence relevant to the claim

- **JUN/bZIP:** sequence branch admitted and selected; RA-SACT `0.6309003079` vs ACST `0.6152611202`, paired gain CI excludes zero.
- **MYO3 SH3:** sequence branch rejected; exact experimental-only fallback; always-on SACT significantly worse.
- **Independent cyclin/SCAPER:** preregistered non-sensitive test; gate rejected sequence transfer before B3 outer scoring (`rho=0.0737910139`, one-sided `p=0.2881423715`); RA-SACT returned ACST exactly at `0.8579108844`, while SACT scored `0.7843338153`.

The independent result strengthens the reliability/fallback evidence. It does not establish a second positive sequence-aware regime and does not create a new novelty claim.

## Classification

| Aspect | Classification |
|---|---|
| KNN / softmax / ridge transfer | established |
| sequence similarity prior | established |
| few-shot target labels | established |
| DMS transfer | established |
| multi-task / multi-assay learning | established |
| collaborative filtering | established |
| mixture/expert gating | established |
| negative-transfer avoidance | established |
| fixed-object sibling-context landscape completion with tiny calibration | potentially distinctive formulation |
| source-only reliability decision + exact experimental-only fallback in that formulation | potentially distinctive operational policy |

## Manuscript language

Allowed:

> We study a low-shot partner-calibrated mutation-landscape completion setting in which complete landscapes from related contexts and a small calibration panel from a previously unseen context are used to predict the remainder of that target landscape. RA-SACT adds a source-only reliability policy that admits sequence-informed transfer only when source data support it and otherwise recovers the matched experimental-only predictor exactly.

Avoid `first-ever`, `globally unique`, `unprecedented`, `new mixture-of-experts`, `new collaborative filtering`, `new sequence-similarity method`, or `first few-shot protein fitness model`.

## Audit conclusion

**No exact formulation collision was identified in this search, but worldwide novelty is not proven.** Publication should rest on the narrow access regime, controlled evidence, conservative negative-transfer policy, prospective independent fallback confirmation, and reproducibility—not on claims of a new primitive architecture.

The package is a publication candidate under that narrow claim. A human domain-expert/systematic literature review remains appropriate before submission.
