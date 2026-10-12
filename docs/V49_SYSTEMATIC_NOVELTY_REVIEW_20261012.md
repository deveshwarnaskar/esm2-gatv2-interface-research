# V49 RA-SACT systematic novelty review — 2026-10-12

## Decision

**No exact formulation collision identified in the reviewed literature; narrow novelty remains plausible, not proven worldwide.**

This review is a submission-facing literature audit for the frozen V49 RA-SACT method. It does not alter the architecture, thresholds, candidate grids, folds, calibration budget, metrics, or any observed score. The protected original holdout remains sealed.

## Exact claim under review

The potentially distinctive contribution is the complete combination of:

1. one mutable protein/object shared across related interaction contexts;
2. matched or near-complete mutation-response landscapes for source contexts;
3. a previously unseen interaction partner/context;
4. only a small target-specific calibration panel for that unseen context;
5. source-only assessment of whether partner-sequence distance is informative about response-landscape distance;
6. sequence-aware transfer admitted only when that source-only reliability test passes and source-only inner validation prefers the sequence-aware expert;
7. exact return to the matched experimental-only predictor when the sequence cue is unsupported;
8. strict separation of target calibration from target outer evaluation.

The paper must not claim novelty for few-shot protein fitness prediction, DMS transfer, protein language models, collaborative filtering, sequence similarity, source selection, generic gating/mixture-of-experts, target-aware transfer, or negative-transfer avoidance by themselves.

## Search strategy

The review combined exact-phrase and concept searches across current scholarly/web indexing and PubMed-accessible literature. Search concepts included combinations of:

- protein fitness + few-shot / low-shot / sparse labels;
- deep mutational scanning + transfer learning / multi-source learning;
- held-out interaction partner / unseen partner / partner-specific mutation landscape;
- sequence similarity + mutation landscape transfer;
- source selection / reliability gating / negative transfer;
- sparse calibration + unseen assay/context;
- multi-partner mutation effect prediction;
- mutation landscape completion / matrix completion / collaborative filtering.

Recent 2026 work was included to reduce the risk of a stale novelty claim.

## Closest protein-fitness and DMS neighbors

### ProteinNPT — Notin et al.

ProteinNPT establishes label-scarce and multi-task protein property prediction with a non-parametric transformer. It is a strong collision against any claim that RA-SACT invents few-shot or non-parametric protein-fitness prediction. It does not instantiate the complete fixed-mutable-protein, complete-sibling-landscape, unseen-partner, tiny-target-calibration access regime with a source-only sequence/landscape reliability switch and exact experimental-only fallback.

### METALIC — Beck et al.

METALIC meta-learns across protein-fitness tasks and adapts to new tasks from sparse labels. It is a strong collision against broad claims around few-shot unseen-task adaptation. Its transfer unit is the assay/task distribution rather than measured sibling-partner landscapes of the same mutable protein, and no exact RA-SACT reliability/fallback policy was identified.

### PRIMO — Teufel et al.

PRIMO combines in-context learning and test-time training for few-shot protein fitness prediction using sparse labels, sequence information, and auxiliary predictions. It removes any broad claim to few-shot support-to-query protein fitness adaptation, but does not match the RA-SACT sibling-context landscape-completion geometry or exact source-only fallback rule.

### FSFP — Zhou et al., Nature Communications 2024

FSFP adapts protein language models using only tens of experimentally labelled mutants and establishes strong few-shot protein-fitness prediction under data scarcity. It is prior art for sparse-label adaptation and rank-focused fitness learning, but not an exact collision with source-landscape transfer among sibling interaction partners.

### Multi-source DMS transfer — Cell Systems 2023

The multi-source DMS literature establishes that DMS data from multiple proteins can improve prediction on a new protein and that strong simple baselines are important. RA-SACT therefore cannot claim generic multi-source DMS transfer. The task geometry differs because RA-SACT holds the mutable protein fixed and transfers across measured interaction contexts/partners with sparse target calibration.

### ProteinNPT / collaborative and multi-task precedent

Older collaborative-filtering and matrix-completion approaches, together with modern multi-task protein models, eliminate broad novelty claims around borrowing information across related measured outcomes. The submission claim is limited to the access regime and conservative reliability policy.

## Interaction-context and partner-specific neighbors

The literature contains many demonstrations that mutational effects and interaction specificity depend on the binding partner/context. The 2025 cyclin study used by the independent RA-SACT confirmation directly measures peptide/cyclin specificity across 11 human cyclins and therefore strongly establishes the biological relevance of partner-dependent landscapes. It is a data/biology source, not an algorithmic collision with RA-SACT.

Partner-aware PPI mutation prediction and interface-effect models likewise establish that partner specificity is not a novel concept.

## Recent 2026 neighbors

### TransE-MDTI (2026)

TransE-MDTI is a few-shot transfer-learning framework for mutation-sensitive drug-target interaction prediction using ESM2-derived mutation-aware representations. It reinforces that mutation-aware few-shot transfer is established. Its target is drug-target interaction prediction, not completion of a held-out partner-specific DMS landscape from sibling partner landscapes with an exact source-only fallback policy.

### Cerebra-Epistasis (bioRxiv, 2026-09-24)

Cerebra-Epistasis performs structure-aware, epistasis-aware protein fitness prediction and low-data extrapolation to higher-order mutants. It is a close neighbor at the landscape-prediction level, but the extrapolation axis is mutation order/epistasis within a protein rather than an unseen interaction context supported by complete sibling-context landscapes.

### Recent PLM/DMS transfer studies

Recent work continues to show that protein-language-model performance under DMS transfer is strongly influenced by dataset structure and split design. This strengthens the need for conservative baseline and leakage controls, but does not reproduce RA-SACT's exact access regime.

## Generic transfer-learning collision

Source selection and negative-transfer avoidance are long-standing transfer-learning topics. Therefore the manuscript must not describe a reliability gate itself as a new machine-learning primitive. The potentially distinctive operationalization is narrower: source-only sequence/landscape association determines whether a partner-sequence cue is eligible, followed by source-only expert selection, with exact reversion to the matched experimental-only predictor under target outer-score isolation.

## Collision matrix

| Prior work family | Few-shot target labels | Multiple source tasks/assays | Same mutable protein across partners | Complete sibling partner landscapes | Unseen partner with tiny calibration | Source-only sequence/landscape reliability decision | Exact experimental-only fallback |
|---|---|---|---|---|---|---|---|
| ProteinNPT | yes | yes/multi-property | not defining regime | no | not defining regime | no | no |
| METALIC | yes | yes | no | no | unseen task | no | no |
| PRIMO | yes | yes | no | no | unseen assay/task | no | no |
| FSFP | yes | meta-training | no | no | sparse target protein labels | no | no |
| Multi-source DMS transfer | limited/new target | yes | generally no | no | new protein/task | no | no |
| Generic source-selection/gating | variable | yes | not protein-specific | no | variable | generic variants exist | generic variants exist |
| RA-SACT | yes | yes | **yes** | **yes** | **yes** | **yes** | **yes** |

The table is intended to define the manuscript claim boundary, not prove uniqueness by absence.

## Final novelty statement for submission

A defensible statement is:

> We introduce RA-SACT as a conservative transfer policy for low-shot sibling-context mutation-landscape completion. The potentially distinctive contribution is the access regime and source-only reliability policy: measured sibling-context landscapes and sparse calibration from a wholly unseen context are combined while target outer outcomes remain isolated; sequence-aware transfer is admitted only when source evidence supports it, otherwise the method returns the matched experimental-only predictor exactly.

Do not write “the first few-shot protein-fitness method,” “the first sequence-aware transfer method,” “the first negative-transfer gate,” or “completely novel worldwide.”

## Residual uncertainty

No search can certify worldwide novelty. The principal remaining external check before journal submission is a conventional human/domain-expert literature review of this narrow claim. That review should focus on older multi-assay DMS, protein-PPI mutation prediction, transfer/source-selection literature, and any 2025–2026 protein-fitness methods not indexed by the searches above.

## Repository consequence

The review does not justify V50 or any retrospective change to V49. The current status remains **A — PUBLICATION-CANDIDATE** under the narrow formulation/policy claim.