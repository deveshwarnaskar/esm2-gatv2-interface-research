# V49 RA-SACT conventional literature review — pass 2 (2026-10-11)

## Scope and claim discipline

This is a second targeted publication-preparation search for collisions with the **complete V49 access regime and decision mechanism**. It is not a proof of worldwide novelty and it does not authorize any architecture change based on frozen outer outcomes.

The exact formulation under review is:

1. one fixed mutable protein;
2. complete or matched-complete mutation-response landscapes for several sibling interaction partners/contexts;
3. a wholly unseen target partner/context;
4. only a tiny target-specific calibration panel exposed;
5. completion/ranking of the remaining target mutation landscape;
6. a source/training-only reliability decision about whether partner-sequence distance is safe to use;
7. exact matched experimental-only fallback when the sequence channel is unsupported or not better in source-only inner selection;
8. strict isolation of target outer outcomes from gate/model selection.

A paper was treated as a direct collision only if it substantially matched this combined formulation, not merely one ingredient such as few-shot learning, multi-partner modeling, negative-transfer mitigation, held-out-protein evaluation, sequence similarity, gating or DMS transfer.

## Search focus in pass 2

Pass 2 emphasized combinations of:

- `held-out partner`, `unseen binding partner`, `same protein`, `multi-partner`, `DMS`, `mutation landscape`;
- `few-shot protein fitness`, `unseen assay`, `target labels`, `in-context adaptation`;
- `negative transfer`, `source selection`, `transferability`, `reliability gate`;
- recent 2025–2026 PPI mutation-effect models with stronger blind/generalization splits.

## Closest additional/re-verified neighbors

### 1. SynFit — same-protein multi-partner fitness modeling

**SynFit: Synergistic Contrastive Learning for Multi-Objective Protein Fitness Prediction and Optimization** (2026 preprint/PMC record).

Primary record:

- https://pmc.ncbi.nlm.nih.gov/articles/PMC13232210/

Why it is close:

- explicitly uses KRAS fitness measurements across six binding partners;
- retains 2,418 variants with complete measurements across all six binding assays;
- jointly learns across the partner-specific objectives and therefore establishes that multi-partner same-protein fitness modeling is not itself novel.

Why it is not the same protocol:

- all six KRAS partner assays participate in joint training;
- the reported KRAS split is variant-level rather than a complete held-out-partner transfer task;
- it does not expose only a tiny calibration panel for a wholly unseen partner and then complete that partner's remaining mutation landscape;
- no source-only sequence/landscape reliability test with exact experimental-only fallback was identified.

**Collision verdict:** strongest same-protein/multi-partner neighbor found, but not an exact V49 access-regime/policy collision.

### 2. METALIC — meta-learning to unseen protein fitness tasks

**Beck et al., METALIC: Meta-Learning In-Context with Protein Language Models**, ICLR 2025.

Primary records:

- https://proceedings.iclr.cc/paper_files/paper/2025/hash/798095a4827e2ce739b16cf23acc876c-Abstract-Conference.html
- https://openreview.net/pdf?id=TUKt7ag0qq

Why it is close:

- meta-learns across fitness-prediction tasks;
- adapts to unseen tasks with in-context information and fine-tuning when task data are available;
- directly removes any broad claim that V49 is the first low-data adaptation method for unseen protein-fitness tasks.

Why it is not the same protocol:

- the transferable object is a learned model across heterogeneous fitness tasks rather than complete sibling-partner mutation landscapes of one fixed mutable protein;
- the target is not defined as a held-out interaction partner with a frozen tiny calibration panel and remaining-landscape completion;
- no V49-style source-only sequence/landscape reliability gate with exact matched experimental-only fallback was identified.

**Collision verdict:** broad few-shot/unseen-task collision; no complete-formulation collision found.

### 3. PRIMO — few-shot adaptation to new proteins and assays

**Teufel et al., Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training** (PRIMO), arXiv 2025.

Primary record:

- https://arxiv.org/abs/2512.02315

Why it is close:

- explicitly targets sparse experimental labels in new proteins and assays;
- uses in-context learning and test-time training to adapt a learned predictor;
- is highly relevant to claim language around few-shot protein-fitness prediction.

Why it is not the same protocol:

- adaptation is learned across many assays rather than direct transfer among complete sibling-partner landscapes for one fixed protein;
- the exact held-out-partner completion geometry was not identified;
- no source-only partner-sequence reliability switch with exact experimental-only fallback was identified.

**Collision verdict:** important few-shot/unseen-assay neighbor; not an exact RA-SACT collision in this pass.

### 4. FSFP — target adaptation from tens of labeled mutants

**Zhou et al., Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning**, Nature Communications 15, 5566 (2024).

Primary records:

- https://www.nature.com/articles/s41467-024-49798-6
- https://pubmed.ncbi.nlm.nih.gov/38956442/

Why it is close:

- adapts protein language models using only tens of labeled single-site mutants from the target protein;
- uses meta-transfer learning, learning to rank and parameter-efficient fine-tuning;
- explicitly retrieves auxiliary protein fitness tasks.

Why it is not the same protocol:

- auxiliary tasks are selected from broader protein-fitness datasets rather than complete sibling interaction-partner landscapes of one fixed mutable protein;
- it does not instantiate a held-out-partner landscape-completion task with a source-only reliability switch and exact matched fallback.

**Collision verdict:** broad low-shot target-label use is established; no exact formulation collision found.

### 5. ProteinNPT — label-scarce non-parametric and multi-task protein prediction

**Notin et al., ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers** (bioRxiv 2023).

Primary records:

- https://pubmed.ncbi.nlm.nih.gov/38106034/
- https://pmc.ncbi.nlm.nih.gov/articles/PMC10723423/

Why it is close:

- explicitly targets label-scarce protein property prediction;
- uses non-parametric transformer ideas and multi-task settings.

Why it is not the same protocol:

- it is a learned transformer approach rather than direct non-parametric sibling-landscape transfer;
- the fixed-protein held-out-partner + tiny target panel + remaining-landscape completion geometry and source-only reliability/fallback mechanism were not identified.

**Collision verdict:** broad `non-parametric`, `label-scarce`, and `multi-task` novelty claims are unavailable to V49; exact formulation remains distinct in this pass.

### 6. CATH-ddG — rigorous unseen-binding-partner generalization and leakage control

**Yu et al., CATH-ddG: towards robust mutation effect prediction on protein–protein interactions out of CATH homologous superfamily**, Bioinformatics 41(Suppl 1), 2025, btaf228.

Primary record:

- https://academic.oup.com/bioinformatics/article/41/Supplement_1/i362/8199350

Why it is close:

- explicitly identifies leakage caused by sharing mutations, homologous proteins, complexes and binding partners across train/test splits;
- constructs a held-out CATH test set with no shared binding partners and substantially harder unseen-family generalization;
- makes strict split hygiene around unseen PPIs/partners an established evaluation concern rather than a V49 novelty claim.

Why it is not the same protocol:

- predicts mutation-induced PPI binding-affinity changes across many complexes;
- it is not a same-mutable-protein sibling-partner landscape-completion task;
- it does not reveal a tiny target calibration panel or conditionally admit a sequence-transfer expert using a source-only landscape/sequence reliability test.

**Collision verdict:** strong collision with broad claims about rigorous held-out-partner evaluation, but not with the complete V49 access regime or policy.

### 7. USP-ddG — mixture-of-experts PPI mutation prediction under CATH-held-out evaluation

**USP-ddG: a unified structural paradigm with data efficacy and mixture-of-experts for predicting mutational effects on protein–protein interactions**, Bioinformatics 42(Suppl 1), 2026, btag249.

Primary record:

- https://academic.oup.com/bioinformatics/article/42/Supplement_1/btag249/8726290

Why it is close:

- uses mixture-of-experts language in a PPI mutation-effect setting;
- adopts the leakage-reduced CATH held-out test set for unseen-superfamily generalization.

Why it is not the same protocol:

- the task is supervised PPI mutation-effect prediction across complexes, not low-shot completion of a held-out partner landscape for a fixed mutable protein;
- no tiny target calibration panel plus source-only sequence/landscape reliability gate with exact experimental-only fallback was identified.

**Collision verdict:** mixture-of-experts and unseen-PPI generalization are not available as broad novelty claims; exact V49 policy/access regime not subsumed.

### 8. DSSA-PPI and other 2026 PPI mutation predictors

**DSSA-PPI: enhancing binding affinity change prediction upon protein mutations using disentangled structure-sequence aware attention**, Chemical Science (2026), DOI `10.1039/D5SC08898D`.

Primary record:

- https://pubs.rsc.org/en/content/articlehtml/2026/sc/d5sc08898d

DSSA-PPI combines structural and ESM-2-derived sequence representations for PPI mutation-effect prediction. It is relevant because sequence-aware PPI mutation modeling and partner annotations are plainly established.

**Collision verdict:** no basis for claims that sequence + PPI context or ESM-2 mutation modeling is novel; task/access regime differs materially from V49.

### 9. Transferability-guided protein-ligand interaction prediction

**A transferability-guided protein-ligand interaction prediction method** (2025).

Primary record:

- https://pubmed.ncbi.nlm.nih.gov/39920915/

Why it is close:

- explicitly quantifies transferability and uses it to mitigate negative transfer in a protein-related prediction problem.

Why it is not the same protocol:

- target task is protein-ligand interaction prediction rather than same-protein sibling-partner mutation-landscape completion;
- the transferability criterion and learned fine-tuning setup are different;
- no exact V49 target calibration geometry or exact matched experimental-only fallback was identified.

**Collision verdict:** transferability-guided negative-transfer mitigation is established and cannot be claimed broadly; not an exact V49 collision.

### 10. Meta-learning to mitigate negative transfer in drug design

**A meta-learning framework to mitigate negative transfer in transfer learning applicable to drug design**, Scientific Reports (2025), DOI `10.1038/s41598-025-22058-3`.

Primary records:

- https://www.nature.com/articles/s41598-025-22058-3
- https://pubmed.ncbi.nlm.nih.gov/41068285/

Why it is close:

- learns to weight/select source samples to reduce negative transfer under low-data target conditions;
- further confirms that negative-transfer-aware source selection is not a novel concept.

Why it is not the same protocol:

- the prediction units are compound-target activity examples rather than mutation landscapes;
- target information enters meta-learning/fine-tuning differently;
- no complete sibling-partner landscape transfer or V49 gate/fallback mechanism is used.

**Collision verdict:** broad negative-transfer mitigation/source selection is prior art; no exact V49 collision.

### 11. Generic 2026 negative-transfer prevention reinforces claim limits

**REFINE**, an ICLR 2026 method, proposes residual target-side feature integration to prevent negative transfer in generic transfer learning.

This is outside protein-fitness prediction but reinforces the manuscript rule that `negative-transfer prevention` itself cannot be presented as the novelty.

**Collision verdict:** conceptual neighbor only, not an access-regime/method collision.

### 12. SPPIDER-seq — partner-aware prediction with grouped leakage control

**SPPIDER-seq: sequence-based partner-aware predictor of protein-protein interaction sites**, Bioinformatics 42(7), 2026.

Primary record:

- https://academic.oup.com/bioinformatics/article/42/7/btag388/8707840

Why it is relevant:

- explicitly models partner-aware PPI information;
- groups all PPI pairs involving the same focal protein into one data subset to prevent focal-protein leakage across folds.

Why it is not the same protocol:

- predicts interaction sites rather than mutation-response landscapes;
- no target calibration panel, sibling landscape transfer, or RA-SACT reliability/fallback policy.

**Collision verdict:** partner-aware modeling and grouped protein/partner evaluation are established; no exact V49 collision.

## Pass-2 synthesis

### Broad claims that are clearly unavailable

The reviewed literature makes the following claims unsafe:

- first few-shot protein-fitness method;
- first low-data target adaptation method;
- first multi-task or non-parametric protein-fitness method;
- first same-protein multi-partner model;
- first partner-aware protein model;
- first sequence-aware PPI mutation model;
- first held-out/unseen-binding-partner evaluation;
- first transferability/source-selection/gating approach;
- first negative-transfer mitigation method;
- first mixture-of-experts protein mutation model.

### Narrow formulation status after pass 2

This pass did **not** identify a publication or preprint that clearly implements the complete combination of:

- one fixed mutable protein;
- several complete sibling-partner mutation landscapes;
- an entire partner/context held out as unseen;
- a predeclared tiny target calibration panel;
- completion/ranking of the remaining target landscape;
- a source-only sequence-versus-landscape reliability decision;
- source-only comparison of sequence-aware versus matched experimental-only transfer;
- exact experimental-only fallback when the sequence channel is unsupported;
- strict isolation of target outer outcomes from that policy decision.

The nearest direct collision remains **SynFit** on same-protein multi-partner fitness modeling, while **METALIC, PRIMO and FSFP** strongly collide with broad few-shot adaptation language, and **CATH-ddG/USP-ddG** strongly collide with broad claims around unseen-partner/PPI generalization and evaluation rigor. Negative-transfer-aware selection and gating have substantial general prior art.

Therefore the defensible manuscript position remains:

> RA-SACT may be distinctive in its **combined held-out-partner low-shot access regime and conservative source-only reliability/fallback policy**, but worldwide novelty is not established and should not be claimed.

## Publication implication

Pass 2 strengthens the existing conservative claim boundary rather than justifying a stronger novelty claim. The paper should make the novelty unit the **specific problem formulation plus policy/evidence package**, not any individual operator.

Before submission, bibliography-level verification should still be performed for final author/year/venue metadata and a human domain expert should review the exact-claim paragraph. No literature result in this pass authorizes tuning V49 or opening the protected PINDER holdout.
