# V47 exact-formulation prior-art update — 2026-10-10

**STATUS: narrow formulation remains potentially distinctive; operator-level novelty is NOT established. Protected original project final holdout remained SEALED.**

## Question

After V29 established that KNN/source weighting, ridge stacking, collaborative filtering, sparse calibration, and generic few-shot protein-fitness prediction are established ideas, V47 asks the narrower 2026 question:

> Is there already a published method whose experimental access regime is the same as ours: one mutable protein measured across multiple partner-specific mutation landscapes, hold out a previously unseen partner/context, reveal only a tiny target-specific calibration panel, use the complete sibling-partner landscapes to adapt to that new partner, and predict the remainder of the new partner's mutation landscape?

This is a literature/claim audit only. No architecture score is produced.

## Strongest neighboring work found

### SynFit (Tu et al., bioRxiv 2026)

- Title: *SynFit: Synergistic Contrastive Learning for Multi-Objective Protein Fitness Prediction and Optimization*.
- DOI: `10.64898/2026.05.21.726972`.
- SynFit jointly learns from multiple functional assays using a shared representation and property-specific predictors.
- Its 2026 case study explicitly analyzes KRAS mutation data across six binding partners.
- Therefore **same-protein / multi-assay / multi-binding-partner learning is not ours to claim as new**.
- The surfaced paper/repository description is joint multi-assay learning; it does not establish the exact held-out-new-partner + tiny-target-calibration + sibling-landscape-completion protocol above.

### FSFP (Zhou et al., Nature Communications 2024)

- DOI: `10.1038/s41467-024-49798-6`.
- Uses merely tens of labeled single-site mutants to adapt protein language models to a target protein/fitness task.
- Therefore **few-shot adaptation from tens of wet-lab labels is not novel**.
- Its framing is target-protein/assay adaptation from a pretrained model, not the exact use of complete sibling-partner mutation landscapes to calibrate a previously unseen interaction partner.

### GVP-MSA / multi-source DMS transfer (Cell Systems 2023)

- Title: *Learning protein fitness landscapes with deep mutational scanning data from multiple sources*.
- DOI: `10.1016/j.cels.2023.07.003`.
- Transfers information from DMS data on multiple source proteins to fitness prediction for another protein.
- Therefore **multi-source DMS transfer is not novel**.
- This differs from holding the mutable protein fixed while the interaction partner/context changes and then using sparse target-partner calibration.

### Pro-Maya (2011)

- Previously recorded in V29.
- Uses collaborative filtering plus known mutation measurements to predict unmeasured mutation effects.
- Therefore **collaborative filtering / matrix-completion style mutation prediction is not novel**.

### SPPIDER-seq (Bioinformatics 2026)

- Partner-aware sequence model using ESM-2 plus cross-attention for partner-conditioned interaction-site prediction.
- Applies partner-specific modeling to hundreds of TP53 interaction partners.
- Therefore **partner-aware conditioning and ESM-2 partner context are not novel**.
- It predicts interaction sites rather than completing a held-out partner's DMS mutation landscape from a tiny target-specific calibration panel.

### SynFit/KRAS and prior multi-partner DMS biology

The literature also contains experimental and modeling studies in which the same or homologous proteins are mutationally profiled across multiple partners/conditions. Consequently, the biological act of comparing partner-specific mutation landscapes is not novel by itself.

## Current collision matrix

| Component / claim | Prior art status |
|---|---|
| few-shot protein fitness from tens of labels | established |
| PLM adaptation with sparse DMS labels | established |
| multi-source DMS transfer | established |
| multi-objective / multi-assay same-protein learning | established |
| same-protein multi-binding-partner modeling | established |
| partner-aware sequence/interaction modeling | established |
| collaborative filtering / matrix completion of mutation effects | established |
| KNN / softmax similarity / ridge source weighting | established mathematics |
| low-shot active/iterative protein optimization | established |
| **held-out partner + tiny calibration + complete sibling-partner landscapes + completion of remainder** | **no exact collision identified in this audit** |

## What may still be distinctive

The remaining potentially distinctive contribution is **the problem/access regime plus its experimental evidence**, not a new primitive mathematical operator:

1. keep the mutable protein fixed;
2. collect complete mutation landscapes against multiple sibling interaction partners/contexts;
3. introduce a previously unseen partner/context;
4. measure only a very small, preregistered calibration subset for that new partner;
5. infer which sibling landscapes are relevant from that sparse calibration information (optionally with a training-justified auxiliary prior);
6. predict/rank the remainder of the unseen partner-specific mutation landscape;
7. evaluate under leave-one-partner/context-out protocols with calibration/evaluation disjointness.

A paper may investigate whether this **partner-calibrated mutation-landscape transfer setting** provides a practically useful way to reduce experimental burden. The method must not be advertised as inventing few-shot learning, collaborative filtering, PLM transfer, multi-task learning, partner-aware modeling, or source weighting.

## Important limitation

`No exact collision identified` is not equivalent to proof of worldwide novelty. Search coverage is finite, terminology varies, and mathematically equivalent work may use labels such as domain adaptation, task-conditioned regression, recommender systems, matrix completion, multi-task learning, or meta-learning rather than "partner-calibrated mutation-landscape transfer."

Therefore the repository should continue to use conservative language until manuscript-stage systematic review and, ideally, external expert review.

## Recommended paper-level claim if the remaining experiments survive

A defensible claim template is:

> We study a low-shot partner-calibration setting for protein mutation landscapes, where complete mutation measurements from related interaction contexts are used together with a small calibration panel from a new context to predict the remainder of that context's mutation-response landscape. Across multiple independently sourced systems, we test when this transfer is reliable and when auxiliary sequence priors help or fail.

Do **not** use:

> We introduce the first few-shot protein fitness method / first collaborative-filtering protein method / first partner-aware mutation predictor / universally novel architecture.

## Decision

`V47_NARROW_FORMULATION_POTENTIALLY_DISTINCT_OPERATOR_NOVELTY_NONE`

The strongest research path is to finish matched-access independent empirical validation and then frame novelty around the held-out-partner low-shot experimental problem and evidence, unless a later exact-equivalence search finds a direct collision.
