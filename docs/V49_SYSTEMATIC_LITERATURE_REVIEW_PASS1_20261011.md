# V49 RA-SACT conventional literature review — pass 1 (2026-10-11)

**Purpose:** publication-preparation review of the narrow RA-SACT novelty boundary after the architecture and Rockefeller outcome were frozen.

**Status:** first conventional search pass, not an exhaustive systematic-review certification and not proof of worldwide novelty. This document may narrow claims; it must not be used to retune V49 on frozen outer outcomes.

## 1. Question being reviewed

The exact V49 formulation under review is not generic protein fitness prediction. It is the combination of:

1. one fixed mutable protein;
2. complete or matched-complete mutation-response landscapes for several sibling interaction partners/contexts;
3. a previously unseen target partner/context;
4. only a tiny target-specific calibration panel revealed;
5. prediction/ranking of the remaining target mutation landscape;
6. a source/training-only reliability decision about whether partner-sequence distance is safe to use;
7. exact experimental-only fallback when the sequence channel is unsupported;
8. no target outer-outcome access for gate/model selection.

The search therefore asked whether prior work reproduces this **complete access regime + reliability-switch policy**, not whether individual ingredients are known.

## 2. Search families used in this pass

Searches covered combinations of:

- `few-shot protein fitness`, `support/query`, `unseen assay`, `held-out assay`;
- `binding partner`, `partner-specific`, `mutation landscape`, `deep mutational scanning`;
- `multi-source DMS`, `transfer learning`, `homolog transfer`, `fitness translocation`;
- `multi-objective`, `same protein`, `multiple binding partners`, `KRAS`;
- `negative transfer`, `source selection`, `reliability gate`;
- exact known neighboring method names from the frozen mechanism audit.

Primary or near-primary sources were prioritized: PubMed/PMC, Nature-family journals, Cell Systems, OpenReview, arXiv and bioRxiv.

## 3. Closest literature found

### 3.1 SynFit — strongest same-protein / multi-partner modeling neighbor

**Tu et al. (2026), “SynFit: Synergistic Contrastive Learning for Multi-Objective Protein Fitness Prediction and Optimization.”** bioRxiv preprint, DOI `10.64898/2026.05.21.726972`.

Why it is close:

- explicitly integrates multiple functional assays for the same protein;
- includes a KRAS case study with six binding partners;
- the KRAS analysis uses six DMS binding datasets, each with 2,418 retained variants having complete measurements across all six binding assays;
- jointly learns across the six assays to identify shared functional constraints.

Why it is not the same protocol:

- the KRAS case study jointly trains on all six partner assays;
- its described split is variant-level (90% training / 10% validation) rather than holding out an entire interaction partner as a wholly unseen target;
- it does not instantiate V49's complete-sibling-landscapes + tiny unseen-partner calibration panel + completion of the unseen partner landscape;
- no source-only sequence/landscape reliability test with exact experimental-only fallback was identified.

**Collision verdict:** closest direct evidence that same-protein, multi-binding-partner fitness modeling is established. It invalidates broad claims such as “first multi-partner mutation model,” but this pass did not find the exact V49 held-out-partner access/evaluation regime.

Reference: `https://pmc.ncbi.nlm.nih.gov/articles/PMC13232210/`

### 3.2 JUN/bZIP multi-partner mutational landscape and MoCHI

**Bendel, Faure & Diss et al. (2024), “The genetic architecture of protein interaction affinity and specificity.”** Nature Communications; PubMed PMID `39402041`.

Why it is close:

- maps how JUN mutations affect binding across the human bZIP interaction-partner family;
- fits a global thermodynamic model across partner contexts;
- directly studies shared versus partner-specific mutational effects.

Why it is not the same protocol:

- the paper is primarily a comprehensive biological/mechanistic analysis of a measured multi-partner landscape;
- it does not define the V49 low-shot unseen-partner completion task with a tiny target calibration panel and source-only transfer-reliability switch.

**Collision verdict:** foundational same-protein multi-partner landscape work and the biological source of the JUN regime, not an exact RA-SACT formulation collision.

Reference: `https://pubmed.ncbi.nlm.nih.gov/39402041/`

### 3.3 KRAS six-partner energetic landscapes / MoCHI

**“The energetic and allosteric landscape for KRAS inhibition.”** Nature (2024), DOI associated with Nature article `10.1038/s41586-023-06954-0`.

Related method: **MoCHI**, an interpretable framework for fitting biophysical models to deep mutational scanning data (PubMed PMID `39617885`).

Why it is close:

- measures mutation effects for KRAS binding to six interaction partners;
- simultaneously fits multiple phenotypes/partner landscapes;
- demonstrates strong shared and partner-specific mutational structure.

Why it is not the same protocol:

- the six partner datasets are modeled jointly as measured phenotypes rather than one entire partner being treated as a new low-shot completion target;
- the objective is mechanistic energetic decomposition, not source-landscape transfer under a target calibration budget;
- no V49-style source-only sequence-reliability gate with exact fallback was identified.

**Collision verdict:** strong multi-partner DMS/mechanistic neighbor; does not remove the narrow held-out-partner low-shot formulation.

References:

- `https://www.nature.com/articles/s41586-023-06954-0`
- `https://pubmed.ncbi.nlm.nih.gov/39617885/`

### 3.4 ProteinNPT — label-scarce, multi-task protein fitness prediction

**Notin et al., “ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers.”** PubMed PMID `38106034`.

Overlap:

- label-scarce supervised protein property prediction;
- non-parametric modeling;
- multi-task/auxiliary-label settings.

Difference:

- learned transformer-based sequence/property prediction rather than direct transfer among complete sibling-partner mutation landscapes;
- no exact held-out-partner + tiny target panel + source-only reliability switch formulation identified.

**Collision verdict:** broad label-scarce/non-parametric novelty is unavailable to V49; exact access-regime collision not found.

Reference: `https://pubmed.ncbi.nlm.nih.gov/38106034/`

### 3.5 METALIC — few-shot adaptation to unseen fitness tasks

**Beck et al., “Metalic: Meta-Learning In-Context with Protein Language Models.”** ICLR 2025 / OpenReview; arXiv `2410.08355`.

Overlap:

- meta-learning across fitness tasks;
- adaptation to new/unseen tasks;
- low-data in-context/fine-tuning regime.

Difference:

- global meta-learning across heterogeneous protein fitness tasks;
- not direct completion of an unseen interaction-partner landscape from complete sibling-partner landscapes of the same mutable protein;
- no exact source-only sequence/landscape reliability gate + exact ACST fallback.

**Collision verdict:** removes any broad claim to first low-data or unseen-task protein fitness adaptation; no exact V49 formulation collision found.

References:

- `https://arxiv.org/abs/2410.08355`
- `https://openreview.net/pdf?id=TUKt7ag0qq`

### 3.6 PRIMO — few-shot unseen-assay adaptation

**Teufel et al. (2025), “Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training.”** arXiv `2512.02315`.

Overlap:

- sparse labels for unseen protein fitness assays;
- support/query-style prediction and test-time adaptation;
- explicit attention to train/test assay separation and sequence-overlap leakage.

Difference:

- learned cross-assay transformer trained over many assays;
- not a fixed-mutable-protein sibling-partner landscape completion setting;
- not a source-only reliability-switch policy with exact experimental-only fallback.

**Collision verdict:** very important for claim language around few-shot unseen-assay fitness prediction, but not an exact RA-SACT collision in this pass.

Reference: `https://arxiv.org/abs/2512.02315`

### 3.7 FSFP — few-shot PLM adaptation with tens of target labels

**Zhou et al. (2024), “Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning.”** Nature Communications 15, 5566; DOI `10.1038/s41467-024-49798-6`.

Overlap:

- target-task adaptation with only tens of experimentally labeled single-site mutants;
- rank-focused training;
- meta-transfer / parameter-efficient adaptation.

Difference:

- adapts protein language models to a target protein/fitness task;
- does not use complete sibling interaction-partner landscapes as the central transferable object;
- no V49 reliability/fallback policy.

**Collision verdict:** low-shot wet-lab adaptation is established; no exact access-regime collision found.

Reference: `https://www.nature.com/articles/s41467-024-49798-6`

### 3.8 Multi-source DMS transfer

**Chen et al. (2023), “Learning protein fitness landscapes with deep mutational scanning data from multiple sources.”** Cell Systems 14(8):706-721.e5; DOI `10.1016/j.cels.2023.07.003`; PMID `37591206`.

Overlap:

- explicitly leverages DMS data from multiple sources;
- evaluates transfer/extrapolation and new-protein prediction.

Difference:

- source tasks are diverse proteins/DMS datasets rather than complete sibling interaction contexts for one fixed mutable protein;
- no tiny unseen-partner calibration panel + sequence-reliability switch + exact empirical fallback.

**Collision verdict:** generic multi-source DMS transfer is established; exact V49 partner-calibrated completion setting not found.

Reference: `https://pubmed.ncbi.nlm.nih.gov/37591206/`

### 3.9 Fitness translocation — 2026 homolog-based source transfer

**Mialland et al. (2026), “Fitness translocation: improving variant effect prediction with biologically-grounded data augmentation.”** Bioinformatics 42(7):btag415; DOI `10.1093/bioinformatics/btag415`; PMID `42324601`.

Overlap:

- transfers measured mutation-fitness information from related sources to a target under data scarcity;
- uses protein-language-model embeddings and homolog selection;
- explicitly addresses data-efficient variant-effect prediction.

Difference:

- transfers variant information between homologous proteins using synthetic embedding-space variants;
- does not hold the mutable protein fixed while changing interaction partners;
- does not use complete sibling-partner landscapes plus tiny target-partner calibration;
- no V49 source-only sequence/landscape gate with exact experimental-only fallback.

**Collision verdict:** an important new 2026 source-transfer neighbor that further narrows broad transfer claims, but it does not reproduce the exact RA-SACT access regime.

Reference: `https://pubmed.ncbi.nlm.nih.gov/42324601/`

### 3.10 DETANGO — 2026 multi-context mutation-effect decomposition

**Ding et al. (2026), “Deconvolving mutation effects on protein stability and function with disentangled protein language models.”** bioRxiv; DOI `10.64898/2026.02.03.703560`; PMID `41676583`.

Overlap:

- mutation-effect prediction across biological contexts;
- uses multidimensional mutation data;
- evaluates KRAS across six binding partners for allosteric/function interpretation.

Difference:

- deconvolves stability- and function-related components of mutation effects using a pLM;
- its KRAS multi-partner use is an evaluation/interpretation setting, not a wholly held-out partner with a tiny calibration panel and completion of the remaining landscape;
- no V49-style reliability-switch policy was identified.

**Collision verdict:** another close multi-context representation/modeling neighbor, not an exact held-out-partner low-shot transfer collision.

References:

- `https://pubmed.ncbi.nlm.nih.gov/41676583/`
- `https://www.biorxiv.org/content/10.64898/2026.02.03.703560v2.full`

### 3.11 Partner-specific interface predictors are a different task

Methods including **PAIRpred**, **BIPSPI**, **PIONEER**, and the 2026 **HandShake** preprint predict partner-specific protein-protein interfaces or contacts. They establish that partner-specific sequence/structure modeling is longstanding and therefore V49 must not claim first partner-aware protein modeling.

However, their output is interface/contact prediction rather than low-shot completion of a target partner's experimental mutation-response landscape from sibling measured landscapes.

**Collision verdict:** important terminology boundary; different target variable and access regime.

Examples:

- PAIRpred PMID `24243399`;
- BIPSPI PMID `30020406`;
- PIONEER PMID `39448882`;
- HandShake DOI `10.64898/2026.06.04.730144`.

## 4. Collision matrix

| Literature family | Few-shot target labels | Same mutable protein | Multiple partner/context landscapes | Entire partner held out | Complete sibling landscapes used directly | Source-only reliability test | Exact empirical fallback | Exact V49 collision? |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| ProteinNPT | yes / label-scarce | sometimes | multi-task | not the defining protocol | no | no | no | no |
| METALIC | yes | not required | cross-task | unseen task/assay, not sibling-partner protocol | no | no | no | no |
| PRIMO | yes | not required | cross-assay | unseen assay | no | no | no | no |
| FSFP | yes | target-specific | auxiliary tasks | no | no | no | no | no |
| Multi-source DMS transfer | can be low-data | no | multi-source proteins | new protein | no | no | no | no |
| Fitness translocation | yes / data-scarce | no | homolog sources | target protein | no | source/homolog selection, different setting | no | no |
| JUN/MoCHI | no low-shot held-out partner protocol | yes | yes | no | measured jointly | no | no | no |
| KRAS/MoCHI | no low-shot held-out partner protocol | yes | yes | no | measured jointly | no | no | no |
| SynFit | supervised multi-assay | yes | yes | no: all six KRAS partners jointly used | no | no | no | **closest same-protein multi-partner neighbor, but no** |
| DETANGO | not V49 low-shot protocol | yes in case studies | yes in KRAS evaluation | no | no | no | no | no |
| RA-SACT V49 | yes | yes | yes | **yes** | **yes** | **yes** | **yes** | target formulation |

## 5. What this pass changes

This pass **does not justify stronger novelty language**. It strengthens the need for narrow phrasing.

The strongest nearby collision is now clearer:

- **SynFit** proves that joint same-protein/multi-binding-partner learning is already explicit and current;
- **JUN/KRAS MoCHI work** proves that comprehensive multi-partner mutation landscapes and shared/partner-specific effects are established;
- **PRIMO, METALIC and FSFP** establish few-shot/unseen-task protein fitness adaptation;
- **multi-source DMS transfer and fitness translocation** establish transfer from related mutation-fitness sources;
- generic source selection and negative-transfer avoidance mean the idea of gating a transfer channel is not itself novel.

What remains potentially distinctive is therefore only the full operational combination:

> **fixed mutable protein + complete sibling-partner mutation landscapes + wholly unseen target partner + tiny target-specific calibration panel + completion of the unseen landscape + source-only sequence/landscape reliability decision + exact experimental-only fallback + outcome-blind outer evaluation.**

No exact published/preprint formulation matching all of those elements was identified in this first conventional search pass.

## 6. Manuscript wording after pass 1

### Safe

> We study a low-shot held-out-partner mutation-landscape completion setting in which complete landscapes from sibling interaction contexts and a small calibration panel from an unseen context are available. Our current literature review found substantial prior work on few-shot fitness prediction, multi-assay learning, multi-partner mutation landscapes, multi-source DMS transfer, partner-aware modeling, and negative-transfer control, but did not identify an exact prior formulation combining this access regime with a source-only sequence-reliability switch and exact experimental-only fallback.

### Do not use

- `first multi-partner protein model`;
- `first few-shot protein fitness method`;
- `first DMS transfer method`;
- `first partner-aware mutation model`;
- `first negative-transfer gate`;
- `first sequence-informed source selector`;
- `globally unique architecture`;
- `worldwide novelty proven`.

## 7. Remaining literature-review work before submission

A second pass should add:

1. citation chaining from SynFit, the JUN paper, KRAS/MoCHI, PRIMO, METALIC, FSFP, the 2023 multi-source DMS paper, and fitness translocation;
2. Google Scholar / Web of Science / Scopus-style forward and backward citation review where available;
3. targeted searches for `matrix completion`, `collaborative filtering`, `multi-task DMS`, `domain adaptation`, `source selection`, and `negative transfer` combined with PPI and mutation-landscape terminology;
4. an expert/manual check specifically for older methods that predict one missing assay/context column from a partially observed mutation-by-context matrix;
5. a dated search log and PRISMA-style inclusion/exclusion record if the final venue expects a systematic-review claim.

Until that is complete, novelty status remains:

**`NARROW_ACCESS_REGIME_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`.**
