# V49 RA-SACT bounded literature refresh — 2026-10-12

**Purpose:** refresh the narrow novelty/collision audit immediately before submission packaging. This is not proof of worldwide novelty and does not replace a human/domain-expert systematic review.

## Search target

The collision target remains the complete V49 formulation rather than any individual primitive:

1. one mutable protein/object held fixed across sibling interaction contexts;
2. essentially complete matched mutation-response landscapes for several source contexts;
3. a previously unseen target context with only a small target-specific calibration panel;
4. prediction/ranking of the disjoint remainder of the target landscape;
5. source/training-only assessment of whether partner-sequence distance is a reliable transfer cue;
6. sequence-aware transfer admitted only when source evidence supports it;
7. exact fallback to the matched experimental-only calibrated-transfer expert otherwise;
8. no target outer-score use for gating/model selection.

## Newly checked 2026 neighbors

### TransE-MDTI — Wang et al., 2026

**Title:** *TransE-MDTI: A Few-Shot Transfer Learning Framework for Mutation-Sensitive Drug-Target Interaction Prediction*  
**Venue:** Proceedings of the 2026 6th International Conference on Bioinformatics and Intelligent Computing  
**DOI:** `10.1145/3809986.3810135`  
**Published:** 22 August 2026

Overlap:

- mutation-aware prediction under data scarcity;
- explicit few-shot transfer learning;
- ESM2-derived mutation-sensitive representations.

Difference from V49:

- target task is mutation-sensitive drug-target interaction prediction rather than completion of an unseen sibling interaction-context mutation landscape;
- it does not instantiate complete measured sibling-context landscapes plus a tiny unseen-partner calibration panel;
- no V49-style source-only sequence/landscape reliability test with exact experimental-only fallback was identified.

Collision verdict: **reinforces that generic mutation-aware few-shot transfer is prior art; no exact V49 formulation collision identified.**

### Cerebra-Epistasis — Wang et al., bioRxiv 2026

**Title:** *From single-sequence structure prediction to protein fitness landscape through a composable, epistasis-aware mutation atlas*  
**DOI:** `10.64898/2026.09.24.753701`  
**Posted:** 24 September 2026

Overlap:

- protein fitness-landscape prediction;
- low-N extrapolation;
- explicit treatment of mutation-landscape structure.

Difference from V49:

- central task is higher-order mutation/epistasis extrapolation from a starting protein and lower-order mutation data;
- it does not use complete sibling-partner response landscapes to complete a sparsely observed unseen interaction context;
- it does not implement V49's source-only partner-sequence reliability switch with exact experimental-only fallback.

Collision verdict: **neighboring low-N landscape work, but a different extrapolation axis; no exact access-regime/policy collision identified.**

### Large-scale ESM-2 DMS benchmark — Banaganapalli, 2026

**Title:** *Decoding protein mutational fitness through evolutionary sequence intelligence: a large-scale ESM-2 benchmark across 217 DMS assays*  
**Journal:** Journal of Proteins and Proteomics  
**DOI:** `10.1007/s42485-026-00217-y`  
**Published:** 2 September 2026

Overlap:

- mutation-fitness prediction;
- protein language-model sequence information;
- broad DMS benchmarking.

Difference from V49:

- evaluates ESM-2 as a strictly zero-shot mutation-fitness predictor;
- V49's validated core is non-parametric measured-landscape transfer and does not use ESM-2;
- no unseen sibling interaction-context calibration/fallback formulation is present.

Collision verdict: **reinforces that PLM/ESM-based mutation-fitness prediction is established and must not be claimed as V49 novelty.**

## Updated claim implication

The 2026 refresh strengthens the need for conservative wording. It does not change the existing audit decision:

`NARROW_ACCESS_REGIME_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`

No exact formulation collision was identified in this bounded refresh, but absence from this search is not evidence of worldwide uniqueness. The submission should continue to sell:

- the specific sibling-context access geometry;
- the source-only reliability decision;
- exact experimental-only fallback;
- controlled evidence across a sequence-helpful regime, a negative-transfer regime, a prospectively frozen fallback confirmation, and retrospective stress testing.

It should not sell KNN, ridge, sequence similarity, calibration, Mantel testing, gating/MoE, few-shot learning, DMS transfer, PLMs, or negative-transfer avoidance as new primitives.

## Required external closure

Before formal journal submission, a human/domain expert should still perform a conventional systematic database review of the narrow claim and verify the final bibliography against the target venue. This is a submission-governance requirement, not permission to alter frozen V49 based on newly observed results.
