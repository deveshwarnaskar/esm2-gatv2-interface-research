# V49 RA-SACT exact-mechanism novelty audit

**Audit date:** 2026-10-11  
**Decision:** `NARROW_ACCESS_REGIME_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`.

This audit is intentionally conservative. A literature/web search cannot prove worldwide novelty, and the generic ingredients of V49 are established. The manuscript contribution, if accepted, must be framed around the complete access regime, the source-only reliability/fallback policy, and the controlled cross-regime evidence—not invention of KNN, softmax weighting, sequence similarity, few-shot learning, multi-task learning, mixture-of-experts, or matrix completion.

## 1. Exact V49 problem statement

The setting is:

1. hold the mutable object fixed within one family;
2. have matched mutation-response landscapes for several sibling interaction contexts;
3. introduce a previously unseen context;
4. reveal only a small target-specific calibration panel;
5. use **source/training information only** to decide whether partner-sequence distance is reliable for transfer;
6. if reliable, choose within the sequence-calibrated transfer family; otherwise use the experimental-only calibrated family;
7. predict/rank the remainder of the unseen context's mutation landscape;
8. keep target calibration and target evaluation disjoint, with no outer-score tuning.

The core full-protein development examples are JUN/bZIP and MYO3 SH3. A separate prospectively frozen independent cyclin/SCAPER test uses a short docking motif as the mutable object and therefore provides orthogonal policy evidence rather than identical-domain replication.

## 2. What is definitely not novel

The following are established and must not be claimed as V49 inventions:

- few-shot protein-fitness prediction from tens of labels;
- support/query or in-context protein-fitness prediction;
- meta-learning across DMS tasks;
- same-protein multi-assay / multi-binding-partner modeling;
- multi-source DMS transfer;
- collaborative filtering / matrix completion of mutation effects;
- KNN, softmax source weighting, ridge/stacking, kernel transfer;
- sequence-similarity priors;
- PLM/ESM features for mutation-effect prediction;
- multi-task protein/PPI mutation prediction;
- mixture-of-experts or gating as a generic ML concept;
- target-aware source selection as a generic transfer-learning concept;
- partner-aware PPI/interface prediction;
- negative-transfer avoidance as a generic principle.

## 3. Strongest neighboring work checked

### ProteinNPT — Notin et al., NeurIPS 2023

Overlap:

- label-scarce protein property/fitness prediction;
- non-parametric conditioning on sequence/property observations;
- multiple labels/properties can be modeled.

Difference:

- learned non-parametric transformer rather than direct measured sibling-landscape transfer;
- does not define the complete V49 fixed-mutable-object / unseen-context / tiny-calibration access regime;
- no exact V49 source-only reliability decision that switches between sequence-calibrated transfer and the matched experimental-only fallback was identified.

Classification: **close few-shot/non-parametric neighbor; no exact formulation collision identified**.

### METALIC — ICLR 2025

Overlap:

- explicit support/query protein fitness prediction;
- meta-training across labeled DMS tasks;
- small labeled support set for a new task.

Difference:

- global meta-model across heterogeneous protein tasks;
- V49 transfers directly among matched sibling contexts for one mutable object;
- V49's distinctive policy question is whether an auxiliary partner-sequence cue is trustworthy, decided from source data before target outer scoring.

Classification: **very close at the few-shot problem-class level; removes broad few-shot novelty claims, but no exact V49 policy/access collision identified**.

### PRIMO — 2025 preprint

Overlap:

- few-shot adaptation to unseen protein assays;
- support labels and unlabeled queries;
- cross-assay learning/test-time adaptation.

Difference:

- learned cross-assay transformer;
- V49 directly exploits measured sibling-context landscapes plus sparse target calibration;
- no exact source-only sequence-reliability test + exact experimental-only fallback identified.

Classification: **important generic unseen-assay collision; not an exact V49 formulation collision**.

### SynFit — 2026

Overlap:

- same-protein data from multiple functional assays/partners;
- multi-objective modeling across related binding landscapes.

Difference:

- joint multi-objective learning rather than a wholly unseen partner/context with a tiny calibration panel and completion of the remaining landscape;
- no V49-style source-only sequence-reliability switch with exact experimental-only fallback identified.

Classification: **close same-protein/multi-partner neighbor; broad multi-partner novelty is invalid, exact access/policy collision not identified**.

### Multi-source DMS transfer — Cell Systems 2023

Overlap:

- multiple DMS sources used to improve fitness prediction;
- transfer to new proteins/tasks.

Difference:

- source tasks are diverse proteins/datasets rather than matched sibling interaction contexts for one mutable object;
- does not instantiate the same sparse target-context calibration and reliability-switch protocol.

Classification: **multi-source DMS transfer established; exact sibling-context completion formulation not identified**.

### FSFP — Nature Communications 2024

Overlap:

- target-task adaptation from tens of experimental labels;
- rank-focused few-shot learning/meta-transfer.

Difference:

- PLM adaptation to target protein/fitness task;
- V49's signal is measured sibling-context landscapes plus explicit source/reliability selection.

Classification: **few-shot wet-lab adaptation established; no exact V49 collision**.

### Pro-Maya / collaborative-filtering line

Overlap:

- known mutation measurements are used to help predict other mutation effects;
- collaborative-filtering concepts.

Difference:

- different mutation/stability access regime;
- no held-out interaction context with tiny context-specific calibration plus complete sibling landscapes.

Classification: **collaborative filtering is old prior art; not the V49 formulation**.

### Modern PPI mutation predictors

Overlap:

- prediction of mutation effects on protein interactions;
- multi-task/transfer strategies for limited mutation data.

Difference:

- supervised sequence/structure-trained affinity prediction rather than direct measured-landscape transfer among sibling contexts with the V49 calibration/fallback protocol.

Classification: **PPI mutation prediction is established; no exact protocol collision identified**.

## 4. Generic transfer-learning collision that limits the gating claim

Target-aware source selection and negative-transfer avoidance are established ideas outside and inside biological ML. Therefore V49 cannot claim generic invention of a reliability gate.

The narrower potentially distinctive operational combination is:

- matched sibling-context response landscapes for one mutable object;
- sparse calibration from a previously unseen context;
- partner-sequence distance as an auxiliary transfer cue;
- response-landscape similarity estimated only from source/training contexts;
- a one-sided source-only association test determining whether the sequence channel is eligible;
- a second source-only predictive comparison requiring SACT to beat ACST before sequence transfer is used;
- exact fallback to the matched experimental-only calibrated predictor when sequence transfer is rejected;
- strict target outer-score isolation.

This is an **access-regime and policy formulation**, not a new mathematical primitive.

## 5. Evidence relevant to novelty framing

The evidence now spans three policy regimes without changing V49:

- **JUN/bZIP:** gate eligible in all frozen folds; sequence-aware expert selected; RA-SACT `0.6309003079` vs ACST `0.6152611202`; paired 95% CI for the gain excludes zero.
- **MYO3 SH3:** gate ineligible in all frozen folds; RA-SACT reproduces the stronger experimental-only baseline exactly while always-on SACT is significantly worse.
- **Independent cyclin/SCAPER:** prospectively frozen non-sensitive test; gate ineligible before B3 outer scoring (`rho=0.0737910139`, one-sided `p=0.2881423715`); RA-SACT returned ACST exactly at Spearman `0.8579108844`, while the available SACT expert scored `0.7843338153`.

The cyclin result independently strengthens the **reliability/fallback evidence**. It does not create a new novelty claim and does not prove a second positive sequence-aware regime.

## 6. Novelty classification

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

## 7. Conservative manuscript wording

Allowed:

> We study a low-shot partner-calibrated mutation-landscape completion setting in which complete landscapes from related contexts and a small calibration panel from a previously unseen context are used to predict the remainder of that target landscape. RA-SACT adds a source-only reliability policy that admits sequence-informed transfer only when source data support it and otherwise recovers the matched experimental-only predictor exactly.

Do not use:

- `first-ever`;
- `globally unique`;
- `unprecedented`;
- `new mixture-of-experts`;
- `new collaborative filtering`;
- `new sequence-similarity method`;
- `first few-shot protein fitness model`.

## 8. Audit conclusion

**No exact formulation collision was identified in this search, but worldwide novelty is not proven.** The surrounding area is crowded enough that publication should rest on the narrow access regime, controlled evidence, conservative negative-transfer policy, prospective independent fallback confirmation, and reproducibility—not on claims of a new primitive architecture.

The current package is a publication candidate under that narrow claim. Before submission, retain a human domain-expert/systematic literature review as an external check.
