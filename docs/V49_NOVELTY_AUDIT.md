# V49 RA-SACT exact-mechanism novelty audit

**Audit date:** 2026-10-11  
**Decision:** `NARROW_FORMULATION_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`

A literature search cannot prove worldwide novelty. This audit therefore asks a narrower question: whether a close prior publication was found that matches the complete V49 access regime and decision policy.

## 1. Exact formulation being audited

The V49 setting is:

1. one mutable protein is held fixed;
2. several sibling interaction contexts/partners provide complete or matched-complete mutation-response landscapes;
3. a previously unseen partner/context is introduced;
4. only a small target-specific calibration panel is revealed;
5. target calibration and target evaluation are disjoint;
6. source/training data alone determine whether partner-sequence similarity is reliable enough to use;
7. if sequence transfer is eligible, training-only model selection still requires it to outperform the experimental-only expert;
8. if sequence transfer is not eligible or not better, the policy returns the matched experimental-only calibrated-transfer predictor exactly;
9. the remaining unseen target landscape is ranked/predicted without outer-score tuning.

The potentially distinctive object is this **full access regime + conservative reliability/fallback policy**, not any individual primitive.

## 2. Definitely not novel

Do not claim novelty for:

- few-shot protein-fitness prediction;
- support/query or in-context protein fitness prediction;
- meta-learning across DMS tasks;
- same-protein multi-assay learning;
- multi-source DMS transfer;
- collaborative filtering / matrix completion of mutation effects;
- KNN, softmax source weighting, ridge/stacking, or kernel transfer;
- sequence-similarity priors;
- PLM/ESM representations for mutation-effect prediction;
- mixture-of-experts or reliability gating as a generic ML concept;
- target-aware source selection or negative-transfer avoidance;
- partner-aware PPI mutation prediction.

## 3. Closest literature checked

### ProteinNPT — Notin et al., NeurIPS 2023

**Source:** `ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers`, NeurIPS 2023, DOI `10.52202/075280-1458`.

Overlap:

- label-scarce protein property prediction;
- non-parametric conditioning on observed labels;
- multi-task protein property settings.

Difference:

- learned transformer formulation rather than direct sibling-context landscape transfer;
- no exact fixed-mutable-protein / unseen-partner / complete-sibling-landscapes / tiny-target-calibration protocol found;
- no source-only reliability test that switches exactly to an experimental-only sibling-landscape baseline.

Verdict: **strong neighboring method; no exact formulation collision identified**.

### METALIC — Beck et al., ICLR 2025

**Source:** `Metalic: Meta-Learning In-Context with Protein Language Models`, ICLR 2025.

Overlap:

- meta-learning over protein fitness tasks;
- small support set for a new task;
- adaptation to unseen fitness tasks.

Difference:

- global learned meta-model across heterogeneous ProteinGym tasks;
- does not use complete sibling-partner response landscapes for one fixed mutable protein;
- does not implement the V49 source-only sequence-reliability switch with exact experimental-only fallback.

Verdict: **very close at the problem-class level; removes any broad few-shot-adaptation novelty claim**.

### PRIMO — Teufel et al., 2025 preprint

**Source:** `Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training`, arXiv `2512.02315`.

Overlap:

- few-shot adaptation to unseen protein assays;
- sparse labels and unlabeled queries;
- cross-assay transfer.

Difference:

- learned transformer with in-context/test-time adaptation;
- no exact complete-sibling-landscape + unseen-partner + source-only reliability/fallback policy found.

Verdict: **important collision for generic unseen-assay few-shot fitness prediction; no exact RA-SACT collision identified**.

### FSFP — Zhou et al., Nature Communications 2024

**Source:** `Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning`, DOI `10.1038/s41467-024-49798-6`.

Overlap:

- protein fitness prediction from merely tens of target labels;
- rank-focused, data-efficient adaptation.

Difference:

- fine-tunes/adapts PLMs to a target task;
- V49 instead transfers measured sibling-context landscapes and uses a training-only reliability decision.

Verdict: **few-shot wet-lab adaptation is established; no exact RA-SACT formulation collision identified**.

### Multi-source DMS transfer — Chen et al., Cell Systems 2023

**Source:** `Learning protein fitness landscapes with deep mutational scanning data from multiple sources`, DOI `10.1016/j.cels.2023.07.003`.

Overlap:

- multi-source DMS transfer;
- transfer to new proteins;
- strong-baseline emphasis.

Difference:

- source tasks are diverse proteins/DMS datasets rather than complete sibling interaction-context landscapes for the same mutable protein;
- V49 uses sparse target-context calibration and an explicit source-only reliability/fallback rule.

Verdict: **multi-source DMS transfer is established; exact partner-calibrated completion policy not identified**.

### SynFit — Tu et al., 2026 preprint

**Source:** `SynFit: Synergistic Contrastive Learning for Multi-Objective Protein Fitness Prediction and Optimization`, DOI `10.64898/2026.05.21.726972`.

Overlap:

- multi-assay / multi-objective protein fitness learning;
- shared and property-specific representations;
- label-efficient use of experimental fitness measurements.

Difference:

- joint learned multi-objective modeling rather than the V49 unseen-partner completion access regime;
- no exact source-only sequence-reliability switch with matched experimental-only fallback found.

Verdict: **strong same-protein/multi-assay neighbor; broad multi-objective novelty is invalid, exact V49 formulation remains uncollided in this audit**.

### Pro-Maya — Wainreb et al., Bioinformatics 2011

**Source:** `Protein stability: a single recorded mutation aids in predicting the effects of other mutations in the same amino acid site`, DOI `10.1093/bioinformatics/btr576`.

Overlap:

- collaborative filtering concepts;
- known mutation measurements help predict unmeasured effects.

Difference:

- protein stability setting across mutations/proteins/positions;
- no held-out interaction partner with a tiny partner-specific calibration panel plus complete sibling-partner landscapes.

Verdict: **collaborative filtering is old prior art; it cannot be claimed as V49 novelty**.

### Sequence-similarity mixture of experts — older biomolecular ML literature

Prior work has explicitly used global protein sequence similarity to organize/select experts for biomolecular sequence labeling. Therefore neither `mixture of experts` nor `sequence-similarity gating` is new in isolation.

Verdict: **the gating primitive and sequence-similarity expert routing are prior art**.

### Tranception / EVE / ProteinGym family

These establish strong evolutionary/PLM/retrieval baselines for mutation-effect prediction and broad benchmark practice. They are important context and possible baselines, but they do not by themselves instantiate the V49 measured-sibling-landscape transfer protocol.

## 4. What remains potentially distinctive

The narrow combination not directly matched in this search is:

- fixed mutable protein;
- complete/matched sibling interaction-context mutation landscapes;
- wholly unseen partner/context;
- tiny target-specific calibration panel;
- prediction of the remaining target landscape;
- source-only estimate of whether partner-sequence distance tracks response-landscape distance;
- conservative admission of sequence-aware transfer only when that source relationship is supported;
- exact fallback to a matched experimental-only calibrated-transfer expert;
- outer-score isolation and no post-hoc tuning.

This is an **access-regime and policy formulation**, not a new mathematical primitive.

## 5. Novelty classification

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
| fixed-protein sibling-partner landscape completion with tiny calibration | potentially distinctive formulation |
| source-only reliability decision + exact experimental-only fallback in that formulation | potentially distinctive operational policy |

## 6. Conservative manuscript wording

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

## 7. Audit conclusion

**No exact formulation collision was identified in this search, but worldwide novelty is not proven.** The surrounding area is crowded enough that publication should rest on the narrow access regime, controlled evidence, conservative negative-transfer policy, and reproducibility—not on claims of a new primitive architecture.

Before submission, retain a human domain-expert/systematic literature review as an external check.