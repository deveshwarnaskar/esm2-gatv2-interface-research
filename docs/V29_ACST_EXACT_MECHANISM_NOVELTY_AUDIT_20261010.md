# V29 ACST exact-mechanism novelty audit — 2026-10-10

**Status: PRELIMINARY NOVELTY AUDIT — no worldwide novelty claim. Protected project final holdout remains SEALED.**

## Candidate mechanism being audited

The current primary mechanism after V25/V26 is **Adaptive Calibrated Sibling Transfer (ACST)**:

1. For one mutable protein, collect mutation landscapes measured against multiple sibling interaction partners / assay contexts.
2. For a new held-out partner, measure only a tiny calibration panel selected without using that partner's unobserved outcomes.
3. Use those calibration values to adaptively choose/weight the already measured sibling-partner landscapes (e.g. softmax similarity weighting or ridge combination).
4. Predict/rank the remaining unmeasured mutations for the new partner.
5. Use nested training-only model selection and evaluate only mutations disjoint from the calibration panel.

ACST does **not** require a PLM, structure model, or de-novo sequence generator. Its claim, if eventually supportable, would be a narrow low-shot *interaction-context mutation-landscape completion* mechanism, not generic few-shot protein fitness prediction.

## Current evidence boundary

- SH3: strict one-panel gain over zero-target consensus was previously established; matched simple transfer equals or slightly exceeds LLRC, motivating ACST.
- JUN/bZIP: matched simple ACST is competitive with LLRC and modestly above consensus, but the simple ACST-vs-consensus paired CI crosses zero.
- KRAS: corrected high-confidence replication is predictive and directionally above consensus on 5/6 partners, but strict paired superiority fails because the confidence interval crosses zero.

Therefore the empirical claim is **heterogeneous cross-family utility/competitiveness**, not universal superiority.

## Closest prior-art families checked

### FSFP — Zhou et al., Nature Communications 2024
Few-shot Protein Fitness Prediction (FSFP) meta-trains/fine-tunes protein language models and uses tens of target-protein labeled mutants to improve fitness ranking. This strongly occupies the broad claim "few target labels improve mutation prediction". It does **not** use the ACST data geometry of multiple sibling interaction-partner landscapes for the same mutable protein and a tiny new-partner calibration panel to adaptively weight those sibling landscapes.

Reference: DOI 10.1038/s41467-024-49798-6.

### Metalic — Beck et al., ICLR 2025
Metalic performs meta-learning/in-context adaptation across many ProteinGym DMS tasks and can fine-tune with low target-task data. This occupies low-data task adaptation across DMS assays. It is not the same as calibration-based selection/weighting of partner-specific sibling landscapes for one protein.

Reference: arXiv 2410.08355 / ICLR 2025.

### PRIMO — Teufel et al., 2025 preprint
PRIMO uses in-context learning and test-time training over sparse experimental labels from many assays for few-shot protein fitness prediction. This is a close conceptual collision at the level of test-time adaptation from sparse labels, but its learned foundation-model mechanism differs from direct adaptive transfer among measured sibling-partner landscapes.

Reference: arXiv 2512.02315.

### ProteinNPT — Notin et al.
ProteinNPT is a non-parametric transformer framework for protein property/fitness prediction and can use supervised assay measurements plus zero-shot covariates. It occupies learned non-parametric adaptation and supervised DMS prediction, but no exact ACST partner-sibling calibration operator was identified.

Reference: official ProteinNPT publication/repository (OATML-Markslab/ProteinNPT).

### GVP-MSA / multi-source DMS transfer — Cell Systems 2023
"Learning protein fitness landscapes with deep mutational scanning data from multiple sources" explicitly transfers information from multiple DMS datasets to new proteins and emphasizes unexpectedly strong simple baselines. This is important prior art against any broad multi-source transfer claim. Its transfer is across proteins/data sources using learned sequence/structure representations, not the exact same-protein/multiple-partner calibration-weighting setup of ACST.

Reference: DOI 10.1016/j.cels.2023.07.003.

### Fitness translocation — Bioinformatics 2026
Fitness translocation uses labeled variants from homologous proteins to generate target-protein synthetic variants in PLM embedding space, with algorithms for selecting useful homolog sources. This is one of the closest conceptual collisions because it adaptively chooses transferable source landscapes under low target data. However it transfers mutation effects across homologous proteins through embedding offsets; ACST transfers among distinct interaction-partner contexts of the same mutable protein and directly weights observed sibling-partner mutation landscapes using target calibration measurements.

Reference: DOI 10.1093/bioinformatics/btag415.

### SynFit — 2026
SynFit jointly learns multiple functional assays for the same protein using a shared encoder and assay-specific predictors. This occupies shared-vs-assay-specific multi-objective fitness modeling. It differs from ACST because ACST is a non/deep-learning low-shot completion rule for a previously held-out interaction context using a small target calibration panel.

### Bendel et al. JUN/bZIP — Nature Communications 2024
The JUN study decomposes mutation effects across a large interaction-partner network into broadly shared and partner-specific components. It is direct biological/mechanistic prior art for the existence of shared and interaction-specific mutation effects. ACST's possible contribution is not that decomposition itself, but using a tiny new-partner calibration panel to adaptively transfer sibling-partner landscapes for prediction of the unmeasured partner-specific landscape.

Reference: DOI 10.1038/s41467-024-53195-4.

## Exact-collision conclusion so far

In the literature and repositories checked in this audit, I did **not** verify an exact prior method with all of the following simultaneously:

- one mutable protein measured against multiple sibling interaction partners/contexts;
- a previously held-out new partner;
- only a tiny experimentally measured calibration panel on that new partner;
- calibration values used to select/weight complete sibling-partner mutation landscapes;
- direct prediction/ranking of the remaining unmeasured mutations for that new partner;
- nested training-only selection with calibration/evaluation separation.

This absence of an exact collision is **not proof of novelty**. Several larger conceptual territories are already occupied: few-shot fitness prediction, meta-learning across DMS tasks, transfer from related proteins, non-parametric supervised adaptation, multi-assay shared/specific modeling, and interaction-specific mutation decomposition.

## Claim wording currently supportable

Potentially defensible after a broader search and stronger validation:

> A simple low-shot partner-context adaptation strategy that uses a small calibration panel to adaptively transfer experimentally measured sibling-partner mutation landscapes to an unseen interaction partner.

Not currently defensible:

- "first few-shot protein fitness method";
- "universally superior";
- "state of the art";
- "world's first adaptive mutation transfer";
- superiority to FSFP, Metalic, PRIMO, ProteinNPT, BA-DDG, StaB-ddG, ProteinGuide, or other systems without same-benchmark matched-access tests.

## Required next novelty checks

1. Search patent/preprint/code literature specifically for interaction-context DMS transfer, multi-partner DMS imputation, matrix completion across PPI partners, collaborative filtering of mutation-by-partner matrices, and active calibration/source weighting.
2. Check whether recommender-system / matrix-completion methods have already been explicitly applied to mutation-by-partner DMS matrices; generic matrix completion is obviously known, but protein-specific application could narrow the claim.
3. Audit PRIMO/Metalic/ProteinNPT supplements and code for any source-task weighting mechanism driven by the target support set that could be mathematically equivalent to ACST.
4. Run at least one additional independent family or a broad leave-family-out benchmark before using architecture-level novelty wording.
5. Compare against generic low-rank/ridge/kernel/collaborative-filtering baselines under exactly matched calibration budgets; if ACST reduces to a standard method, novelty must be framed around the biological problem formulation/evaluation rather than the operator.

## Decision

**Keep ACST as the current simplest primary mechanism, but keep novelty claim = NONE pending the remaining exact-mechanism and mathematical-equivalence audit.**

The strongest current paper direction is not "a huge new neural architecture". It is a carefully validated low-shot interaction-context adaptation problem with strong simple baselines, cross-family evidence, and explicit negative results showing when complexity is unnecessary.

## Additional mathematical-equivalence warning: Pro-Maya collaborative filtering (Bioinformatics 2011)

A targeted matrix-completion/collaborative-filtering search identified an older and highly relevant mathematical precedent: **Pro-Maya** (Gonnelli et al./related Bioinformatics 2011 work, "Protein stability: a single recorded mutation aids in predicting the effects of other mutations in the same amino acid site"). Pro-Maya adapts a BellKor-style collaborative-filtering baseline and combines it with content features/Random Forest prediction. Critically, it uses already known mutation ΔΔG values to improve prediction of other unmeasured mutation effects.

This does not reproduce ACST's biological/data setup: Pro-Maya pools protein-stability mutation records and exploits measurements at mutation sites, whereas ACST treats interaction partners/contexts as the transferable source dimension and uses a tiny held-out-partner calibration set to weight complete sibling-partner landscapes. Nevertheless, it establishes that **collaborative filtering + sparse known mutation measurements → prediction of unmeasured mutation effects is old prior art**.

Consequence: any novelty wording must explicitly exclude generic collaborative filtering, sparse-label matrix completion, neighbor weighting, or ridge combination as the contribution. The only potentially differentiating claim remaining is the partner-context formulation/protocol: adapting across multiple interaction-specific mutation landscapes of the same mutable protein to a previously unseen partner from a very small calibration panel, with strict calibration/evaluation separation and cross-family validation.

Reference: Bioinformatics 27(23):3286–3293 (2011), PMID 21998155.

## Additional targeted equivalence checks — 2026-10-10

### SynFit (2026)
SynFit explicitly analyzes KRAS across six binding-partner assays and learns shared versus assay-specific functional structure. This is direct prior art for joint multi-partner mutation modeling of the same mutable protein. However, the audited description uses joint learned representations/predictors across assays; it does not implement the ACST access regime of holding out a partner, revealing only a tiny calibration panel on that partner, then adaptively weighting complete sibling-partner landscapes to predict the remainder. Therefore SynFit narrows the novelty boundary but is not an exact operator collision.

### PIONEER / SPPIDER-seq partner-aware PPI modeling
PIONEER and SPPIDER-seq establish that partner-specific protein interaction context itself is old territory. PIONEER predicts partner-specific interfaces and validates mutation-interaction effects at scale; SPPIDER-seq uses ESM-2/cross-attention for partner-aware interface prediction and explicitly discusses mutation-impact modeling as an extension. These works prevent any claim that partner-awareness is itself novel. Neither audited method uses sparse experimental measurements on the new partner as a calibration support set to transfer a measured sibling mutation matrix.

### Matrix-completion / collaborative-filtering precedents beyond Pro-Maya
Collaborative filtering and matrix completion have long been applied to biological missing-data problems, including genetic interaction matrices. Thus ACST cannot claim novelty from matrix completion, neighborhood weighting, low-rank completion, or recommender-system mathematics. Its only remaining candidate distinction is the specific interaction-partner DMS access regime and experimentally calibrated source-transfer protocol.

### Patent search boundary
A targeted patent search found broad few-shot protein optimization / DMS learning claims, including EVOLVE-Pro-style few-shot active learning and generic DMS-based sequence-property optimization. No searched patent was verified to disclose the exact ACST combination of complete sibling-partner mutation landscapes + tiny held-out-partner calibration panel + calibration-driven sibling weighting + completion of the remaining partner-specific mutation landscape. This is not a freedom-to-operate opinion and does not establish patent novelty.

## Updated audit decision

After the targeted literature, code-concept, matrix-completion, partner-aware PPI and patent searches, I still did not verify a line-for-line prior implementation of the full ACST access regime. But the mathematical ingredients and all broad conceptual components are heavily occupied. Therefore the strongest scientifically defensible novelty hypothesis is narrow:

> **experimentally calibrated transfer across multiple interaction-partner mutation landscapes of the same mutable protein to complete a previously unseen partner-specific mutation landscape from a tiny support panel.**

This remains a **novelty hypothesis, not a novelty claim**, until the matched matrix-completion challenge and at least one further independent-family or broad benchmark result are complete. If a standard collaborative-filtering/matrix-completion baseline matches ACST under identical access, the paper contribution must be framed primarily as the biological problem formulation, benchmark/protocol, and empirical finding rather than a new mathematical architecture.

## Mathematical-equivalence resolution

The remaining ACST operator family can now be classified without another outer experiment:

- `NEAREST` / `KNN` sibling transfer is standard memory-based or user-based collaborative filtering, with partners as users/rows and mutations as items/columns.
- calibration-distance softmax weighting is a standard distance-kernel / Nadaraya-Watson-style user-based collaborative-filtering estimator: similarity is computed on the observed support items and used to weight each sibling row for missing-item prediction.
- full-ridge sibling combination is ordinary regularized linear stacking/regression using sibling landscapes as predictors fit on the observed target-support entries.

Therefore **ACST is not a new mathematical architecture/operator**. Running another experiment merely to show this equivalence would not rescue operator novelty. The research contribution, if pursued, must be framed around the biological data geometry and experimental protocol: same mutable protein, multiple interaction-partner mutation landscapes, tiny held-out-partner calibration, strict support/query separation, and cross-family testing of whether related partner landscapes can cheaply complete an unseen interaction-specific landscape.

This conclusion strengthens the negative-control story but narrows the novelty claim. If a genuinely new architecture is still required, it must add a nontrivial mechanism that is not reducible to nearest-neighbor/kernel/ridge/matrix-completion transfer and then beat these ACST/CF baselines under the same access budget.
