# V49 RA-SACT exact-mechanism novelty audit — 2026-10-11

**Decision: `NARROW_ACCESS_REGIME_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`.**

This audit updates V47 after the prospectively frozen Rockefeller confirmation. It is intentionally conservative: a web/literature search cannot prove worldwide novelty, and generic ingredients of V49 are established. The publishable scientific angle, if retained, is the narrowly defined access regime, the training-only reliability decision, and the empirical evidence across regimes—not invention of KNN, softmax weighting, sequence similarity, few-shot learning, multi-task learning, mixture-of-experts, or matrix completion.

## 1. Exact V49 problem statement

The setting is:

1. hold the mutable protein fixed;
2. have essentially complete mutation-response landscapes for several sibling interaction partners/contexts;
3. introduce a previously unseen partner/context;
4. reveal only a tiny target-specific calibration panel;
5. use **training/source information only** to decide whether partner-sequence distance is reliable for transfer;
6. if reliable, choose within a sequence-calibrated source-transfer family; otherwise use the experimental-only calibrated family;
7. predict/rank the remainder of the unseen partner-specific mutation landscape;
8. evaluate with target calibration and target evaluation disjoint, and with no outer-score tuning.

The current implementation is V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT). Its novelty must be assessed at the level of this complete access/evaluation regime, not by individual mathematical primitives.

## 2. What is definitely not novel

- few-shot protein-fitness prediction from tens of labels;
- support/query or in-context protein-fitness prediction;
- meta-learning across DMS tasks;
- same-protein multi-assay / multi-binding-partner modeling;
- multi-source DMS transfer;
- collaborative filtering / matrix completion of mutation effects;
- KNN, softmax source weighting, ridge/stacking, kernel transfer;
- sequence-similarity priors;
- PLM/ESM features for mutation-effect prediction;
- multi-task protein-PPI mutation prediction;
- mixture-of-experts or gating as a generic ML concept;
- target-aware source selection as a generic transfer-learning concept;
- partner-aware PPI/interface prediction.

## 3. Strongest collision candidates checked

### ProteinNPT — Notin et al., NeurIPS 2023

Paper/code: `ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers` (NeurIPS 2023; PMID 38106034; official code `OATML-Markslab/ProteinNPT`).

Overlap:
- label-scarce protein property/fitness prediction;
- can condition jointly on sequence and observed property labels;
- supports multiple target/property labels and auxiliary labels.

Difference from V49:
- ProteinNPT is a learned non-parametric transformer for sequence/property prediction, normally trained/evaluated within selected assays/tasks;
- it does not define the V49 fixed-mutable-protein / unseen-partner / complete-sibling-landscapes / tiny-target-calibration access regime;
- it does not use V49's source-only regime test to switch exactly between sequence-calibrated and experimental-only sibling-landscape transfer.

Collision verdict: **strong neighboring few-shot/non-parametric method, not an exact formulation collision found here**.

### METALIC — Beck et al., ICLR 2025

Paper: `METALIC: Meta-Learning In-Context with Protein Language Models`, ICLR 2025, OpenReview `TUKt7ag0qq`.

Overlap:
- explicitly formulates protein fitness prediction with support/query sets;
- meta-trains over many labeled DMS tasks;
- at inference uses a small labeled support set for a new task and predicts unlabeled queries;
- therefore generic few-shot support-to-query protein fitness prediction is established and cannot be claimed by V49.

Difference from V49:
- METALIC learns a global meta-model across heterogeneous ProteinGym tasks/proteins;
- V49 has a fixed mutable protein and complete sibling-partner landscapes and transfers directly among those measured landscapes;
- V49's distinctive policy question is whether a specific auxiliary partner-sequence channel is trustworthy for this unseen context, decided from source/training data with an exact conservative fallback.

Collision verdict: **very close at the problem-class level; removes any broad claim to few-shot task adaptation, but no exact sibling-partner landscape-completion + training-only reliability-switch collision identified**.

### PRIMO — Teufel et al., 2025 preprint

Paper: `Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training`, arXiv `2512.02315`.

Overlap:
- few-shot adaptation to unseen protein assays;
- support labels and unlabeled queries are encoded in-context;
- test-time training improves adaptation to the unseen assay;
- explicitly trains over many experimental fitness assays.

Difference from V49:
- PRIMO is a learned cross-assay transformer using sequence information, auxiliary zero-shot predictions, pretraining and test-time adaptation;
- V49 directly exploits complete sibling-context response landscapes of the same mutable protein and a tiny new-context panel;
- V49 includes a pre-outcome source-only statistical reliability gate whose purpose is negative-transfer avoidance and exact fallback.

Collision verdict: **important 2025 collision for generic unseen-assay few-shot fitness prediction; not an exact V49 access/policy collision found here**.

### SynFit — Tu et al., 2026

Paper: `SynFit: Synergistic Contrastive Learning for Multi-Objective Protein Fitness Prediction and Optimization`, DOI `10.64898/2026.05.21.726972`.

Overlap:
- same-protein data from multiple functional assays;
- KRAS example jointly models six binding partners;
- exploits shared information across related binding landscapes.

Difference from V49:
- SynFit trains jointly on the available objectives/partners and uses property-specific predictors;
- the reported KRAS protocol does not hold out an entirely unseen partner while revealing only a tiny calibration panel and completing the rest of that partner landscape;
- no V49-style training-only sequence-reliability test + exact experimental-only fallback was identified.

Collision verdict: **closest same-protein/multi-binding-partner neighbor; broad multi-partner novelty is invalid, exact V49 held-out-partner access regime remains uncollided in this audit**.

### GVP-MSA multi-source DMS transfer — Cell Systems 2023

Paper: `Learning protein fitness landscapes with deep mutational scanning data from multiple sources`, DOI `10.1016/j.cels.2023.07.003`.

Overlap:
- learns from multiple DMS sources to improve fitness prediction;
- includes transfer to a new protein and strong baseline analysis.

Difference from V49:
- source tasks are diverse proteins/DMS datasets rather than complete sibling-partner landscapes for the same mutable protein;
- V49 uses sparse target-partner calibration and source-landscape matching under a fixed mutable sequence.

Collision verdict: **multi-source DMS transfer established; exact partner-calibrated landscape completion not identified**.

### FSFP — Zhou et al., Nature Communications 2024

Paper: `Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning`, DOI `10.1038/s41467-024-49798-6`.

Overlap:
- target-task adaptation with merely tens of experimentally labeled mutants;
- rank-focused training and meta-transfer learning.

Difference from V49:
- FSFP adapts a PLM to a target protein/fitness task;
- V49's signal is measured sibling-partner landscapes plus target calibration, with explicit source/reliability selection rather than PLM fine-tuning.

Collision verdict: **few-shot wet-lab adaptation established; no exact V49 collision**.

### Pro-Maya — Masso & Vaisman-era collaborative filtering line, 2011

Paper: `Protein stability: a single recorded mutation aids in predicting the effects of other mutations in the same amino acid site` (PMID 21998155).

Overlap:
- uses known mutation measurements to help predict unmeasured mutation effects;
- employs collaborative-filtering concepts.

Difference from V49:
- predicts protein stability changes across mutations/proteins/positions;
- does not instantiate a held-out interaction partner with a tiny partner-specific calibration panel plus complete sibling-partner landscapes.

Collision verdict: **collaborative filtering is old prior art; not the complete V49 access regime**.

### Pythia-PPI / MpbPPI and related PPI mutation predictors

Pythia-PPI and MpbPPI are modern supervised/multitask PPI mutation-effect predictors using pretrained/structural representations and, in some cases, self-distillation or geometric pretraining.

Overlap:
- prediction of mutation effects on PPIs;
- multitask/transfer strategies for limited mutation data.

Difference from V49:
- they predict binding-affinity changes from sequence/structure-trained models;
- V49 performs measured-landscape transfer among sibling interaction contexts and uses sparse calibration for an unseen context.

Collision verdict: **PPI mutation prediction is established; no exact V49 protocol collision**.

## 4. Generic transfer-learning collision that limits the gating claim

Target-aware source selection and negative-transfer avoidance are established ideas outside protein fitness, and negative transfer is explicitly discussed in biological multi-task binding models. Therefore V49 cannot claim generic invention of a reliability gate or source selection.

V49's narrower potentially distinctive feature is the **specific operationalization**:

- sequence distance between sibling partners provides the auxiliary transfer cue;
- response-landscape similarity is estimated only from source/training contexts;
- a one-sided permutation/Mantel criterion determines whether the sequence cue is eligible;
- an eligible regime still requires inner selection to prefer SACT;
- an ineligible regime returns the exact matched experimental-only ACST predictor rather than a learned blended expert;
- the gate is evaluated under held-out-partner, low-shot target calibration without target outer-score access.

This combination may be paper-worthy as a conservative policy for this access regime, but the mathematical ingredients are not new.

## 5. Evidence after Rockefeller confirmation

The evidence now spans three qualitatively different regimes:

- **JUN/bZIP:** V49 gate eligible `6/6`; sequence-aware expert selected `6/6`; RA-SACT Spearman `0.6309003079` vs ACST `0.6152611202`; paired 95% CI for the gain `[0.0081278630, 0.0239528341]`; wins `34/52`.
- **SH3:** gate ineligible `4/4`; V49 reproduces SIMPLE_SELECTOR exactly at Spearman `0.7661099865`, avoiding the negative V37 sequence-transfer result.
- **Rockefeller antibody escape, prospective C144 target:** gate ineligible before target outer scoring (`rho=-0.0071428571`, one-sided `p=0.4093181364`); V49 selected ACST and produced Spearman `0.4108744338` with 20,000-block-bootstrap 95% CI `[0.3315702976, 0.4883030476]`; no post-score tuning; the original PINDER holdout remained sealed.

The Rockefeller result is evidence for the protective/fallback half of V49, not evidence that V49 beats ACST on that external target.

## 6. Claim boundary

### Supported / defensible framing

> We study low-shot partner-calibrated mutation-landscape transfer: complete mutation-response landscapes from related interaction contexts are combined with a small calibration panel from a previously unseen context to predict the remainder of that context's landscape. RA-SACT adds a training-only reliability test that activates sequence-aware transfer only in regimes where source data support it, otherwise reverting exactly to experimental-only calibrated transfer.

### Not supported

Do not claim:

- first few-shot protein-fitness method;
- first in-context/support-query protein method;
- first multi-partner mutation predictor;
- first DMS transfer method;
- first collaborative-filtering protein method;
- first target-aware source-selection method;
- first mixture/gating method;
- first use of sequence similarity for transfer;
- universal superiority over ACST or PLMs;
- worldwide proof of novelty.

## 7. Publication-readiness verdict from this audit

**`INTERESTING_AND_EMPIRICALLY_SUPPORTED; NARROW_NOVELTY_CLAIM_ONLY`.**

No direct publication found in this audit reproduces all of the following at once: fixed mutable protein, complete sibling-partner mutation landscapes, wholly unseen partner/context, tiny target-specific calibration panel, completion of the remaining partner landscape, and a source-only reliability rule that conditionally admits a sequence prior with exact experimental-only fallback.

However, METALIC, PRIMO, ProteinNPT, SynFit, FSFP, multi-source DMS transfer, and generic source-selection/gating literature make the surrounding territory crowded. The paper should sell the **access regime + conservative reliability policy + prospectively controlled cross-regime evidence**, not a new primitive neural architecture.

Before submission, this should still receive a conventional systematic database/search review and human domain-expert check; the present audit is strong enough to freeze conservative manuscript claim language, not to certify worldwide novelty.
