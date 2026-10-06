# Prospectively versioned wet-lab binder source lead — 2026-10-06

**Status: metadata-only source triage; no family clearance, design score, or novelty claim.** This was found after the Pierce/DeepRank-Ab V2 population was frozen, so it **cannot be added to V2**. If used, freeze a new V3 source and exclusion protocol before any case-level metric or model score.

## Primary release and scope

[Anthropic protein binder design data release](https://huggingface.co/datasets/Anthropic/claude-protein-binder-design), CC-BY-4.0, reports 1,440 de novo 50–120 residue miniprotein designs against 16 targets. Two independent vendors assayed designs with different expression/display formats and SPR/BLI style readouts. The card reports 354 binders among 1,320 designs from 15 targets; the 120 mature GDF-8 assays were inconclusive owing to target aggregation/nonspecific surface binding and are excluded from that fraction. This 354/1320 is **the source's adjudication**, not our reanalysis or an independent-family success rate.

The release offers linked per-design sequence, design model, binding call/kinetics, raw traces, target construct, and co-fold structures/PAE. A 33 MB docs/tables/manifests archive is offered for bounded metadata-first acquisition, instead of the 5.65 GB full design archive or 74.5 GB all-seed structure tier. The 16 named targets include EGFR, PD-L1, TNF-α and VEGF-A, which require explicit overlap screening against historical anchors and other prospective sources.

## Suitability and limits

- **High-value endpoint:** measured hit/non-hit and kinetics across varied target proteins allows sequence-generation outputs to be tested against a binding-relevant outcome. The two-vendor disagreement, expression failure and inconclusive GDF-8 cases require source-defined handling; a “nonbinder” call can reflect assay or expression limitations.
- **Key mismatch:** every de novo design can have a distinct sequence **and** binder backbone/pose. Raw hit enrichment confounds sequence choice with backbone quality and design pipeline. It cannot by itself identify per-residue `P1-P0` mutational utility at one fixed backbone or justify labeling alternative poses nonbinding. Same-backbone multiple-sequence groups, if any, must be verified from source provenance before use for that endpoint.
- **Predicted geometry:** design models/co-folds are not experimentally solved complexes. Physical pose gates, modeled-structure uncertainty, full target/binder chain coverage and independent sequence/domain/interface family exclusion remain required. In-silico confidence is not a wet-lab label.
- **New V3 gate if invoked:** pin dataset commit, source docs/tables hash, stable IDs, 15/16 target handling and leave-one-target/family grouping; exclude all protected project sources and original validation/final holdout. Freeze negative-call and assay-disagreement treatment before performance inspection; separate target/backbone effects with matched same-backbone subsets or explicit within-target covariates; report cluster intervals and per-target results. Do not train on all 15 and call random-design splitting independent confirmation.

[ANDD](https://www.nature.com/articles/s41597-026-06878-0) is another broad antibody/nanobody source with structure/antigen/affinity metadata, but includes predicted affinity labels and merged datasets, so measured-only filtering and provenance de-duplication are necessary before use. It is not in V2 and has not been screened here.

## Decision log

- **Fact:** a public two-vendor measured binder source exists and its metadata is accessible without downloading massive raw-structure tiers.
- **Failure:** no verified joint fixed-backbone mutation × eligible wrong-pose cohort has been found; this source does not automatically supply one.
- **Hypothesis:** a prospective V3 split may supply a real binding outcome for generated binder candidates, possibly supporting an independent sequence-design comparison.
- **Novelty claim:** **none**.
