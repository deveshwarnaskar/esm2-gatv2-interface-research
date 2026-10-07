# Novelty collision update — 2026-10-08

**Status:** literature/capability audit update only. **Novelty claim: NONE.** This note narrows the surviving hypothesis and must not be read as architecture approval or experimental success.

## Why this update exists

A fresh search for methods closest to the current conditional target-differential 20-AA design hypothesis found additional 2026 collisions that materially weaken any broad claim around "interaction-specific mutation effects" or "PLM + graph attention for partner-specific mutation consequences".

## Newly important collisions

### eSIG-Net — Nature Methods 2026

Pan et al., *eSIG-Net: an interaction language model that decodes the protein code of single mutations*, Nature Methods 23, 1115–1120 (2026), DOI: `10.1038/s41592-026-03086-x`.

Relevant capability: a mutation-centric interaction language model that uses protein sequence embeddings and contrastive learning to predict **interaction-specific perturbation caused by single mutations**, including different effects of one mutation across interaction partners. This means "predict target/partner-specific mutation effects" is already occupied as a broad capability.

Important distinction from the surviving project hypothesis: eSIG-Net is a sequence-based **interaction-effect predictor**, not a verified fixed-backbone inverse-folding model emitting a normalized 20-AA design distribution at each binder site.

### MutPred-PPI — 2026

*Predicting interaction-specific protein–protein interaction perturbations by missense variants with MutPred-PPI* (2026).

Relevant capability: AlphaFold3-derived complex contact graphs + protein-language-model embeddings + graph attention are used to predict whether a missense mutation disrupts a **specific PPI**, with evaluation including unseen proteins.

This is a particularly direct collision with any broad claim such as "PLM + graph attention learns mutation-specific effects at a protein interface" or "structure-aware graph attention separates interaction-specific from generic mutation effects." Those claims must be rejected as novelty.

Important distinction from the surviving hypothesis: this is a scalar/binary interaction-perturbation predictor, not a fixed-backbone 20-AA sequence generator trained as an inverse-folding distribution.

### ProteinGuide — Nature Biotechnology 2026

Xiong et al., *Property guidance for protein sequence generative models with ProteinGuide*, Nature Biotechnology (2026), DOI: `10.1038/s41587-026-03207-z`.

Relevant capability: experimentally trained property predictors can guide sequence generative models including ProteinMPNN, ESM3, ESM C, diffusion/flow-matching models, including multi-property and on/off-target optimization. Therefore broad claims such as "use assay measurements to shift ProteinMPNN/PLM sequence probabilities" or "guide generation using competing desired properties" are occupied.

Important distinction from the surviving hypothesis: the exact project question is narrower — whether a target-structure-conditioned, per-position 20-AA **interaction residual**, trained/evaluated on the same mutation across matched protein target contexts with explicit target-independent quality control, generalizes to unseen binder and target families. ProteinGuide does not by itself establish that exact joint setup.

## Consequence for the current candidate

The following are now explicitly **not** defensible novelty claims:

- interaction-specific mutation-effect prediction;
- PLM embeddings + graph attention for partner-specific mutation effects;
- target-aware mutation scoring;
- experimental-property-guided ProteinMPNN/PLM generation;
- multi-property or on/off-target sequence guidance;
- 20-AA probability output;
- fixed-backbone inverse folding by itself;
- quality/stability correction by itself;
- target-conditioned inverse folding by itself.

The only surviving possible gap is the full **joint** capability, approximately:

1. fixed binder backbone and fixed design mask;
2. normalized 20-AA binder distribution;
3. explicit protein-target structural conditioning;
4. target-dependent per-AA interaction contribution separated from target-independent binder quality/nuisance effect;
5. supervision/evaluation from repeated measured mutation × target-context observations for the **same mutation**;
6. prospective both-binder-and-target family/domain separation;
7. evidence beyond binder-only ProteinMPNN, full-complex ProteinMPNN/LigandMPNN, interaction-perturbation predictors, and assay-guided generation baselines.

This intersection is **not yet proven absent from prior art** and **not yet supported by an eligible multi-family measured data matrix**.

## Updated architecture decision

**CONDITIONAL CANDIDATE — MORE EVIDENCE REQUIRED.**

Do not train/promote a final architecture merely because the components can be assembled. First finish the exact joint-mechanism audit and measured-data eligibility gate. If an exact equivalent is found, reject the candidate. If sufficient family-clean paired data do not exist, downscope to a benchmark/negative feasibility contribution rather than manufacture novelty.

## Immediate next actions

1. Add eSIG-Net and MutPred-PPI to the mandatory matched/collision matrix.
2. Treat ProteinGuide as a mandatory generative-property-guidance comparator for broad claims.
3. Finish the frozen AbDist fallback evaluation without changing the protocol.
4. Verify SEPIA/raw paired mutation-target measurements and family mappings before counting any source as a training route.
5. Only freeze a final architecture if the exact joint mechanism survives and the data gate provides enough independent families.
