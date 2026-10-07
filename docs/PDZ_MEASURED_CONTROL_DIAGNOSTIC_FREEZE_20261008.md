# PDZ measured-control diagnostic: source and analysis freeze

This is a separate descriptive/falsification diagnostic, not a novel architecture, design run, family-generalization confirmation, or reopening of V6. Preserve the concurrent KRAS structure gate on b0173e43c68af2d7e82ffe9300310661ce2d8a97.

Source: Martí-Aranda and Lehner, Nature Communications 2026, DOI 10.1038/s41467-026-71005-x. Official analysis code pinned to lehner-lab/PDZ_homologs at 657054dda770465c108869e2b68e7035713c14b4; raw/processed release referenced by the official README: Zenodo 15978782. Pin downloaded bytes before analysis. Inspect file inventories before selecting individual tables; do not treat inferred energies as independent experimental truth.

Cohort definition, before any new outcome comparison:
- Only human PDZ domains already identified by the paper as having two peptide contexts: PSD95-PDZ2 (CRIPT/NMDAR2A) and NHERF3-PDZ1 (UHMK1/DAP-1).
- Join the exact same protein-level single-AA substitution across both contexts and the appropriate abundance/folding-control record. If matching needs sequence coordinates, document that mapping. Synonymous, stop, double/multiple mutants, or ambiguous mappings are not single-AA target contrasts.
- Require finite quantitative values under source-provided QC. Do not select on improvement, significance, absolute effect size, inferred binding utility, or later model predictions.
- Preserve duplicates across library blocks/assay replicates. Resolve them from source provenance before joining; never cross-join ambiguous duplicates.
- Treat all PDZ domains as one coarse binder family. Two domains, four contexts or thousands of rows do not establish independent-family transfer.

First outputs: exact table/byte pins; assay/model-inference provenance; matched observation counts; missingness/duplicate audit; distinction between measured abundance and model-inferred folding/binding energy. No inference of an eligible training cohort from publication totals.

If accessible measured outcomes support the join, report descriptive relations of cross-context differences to independently observed abundance, with paired rows grouped by residue position for uncertainty. Model-inferred energy contrasts may be reported separately as secondary, explicitly dependent on the source thermodynamic model. No categorical sequence-design distribution is trained or calibrated here.

The inference question is whether target differences remain associated with measured quality, not whether a particular mutation should be designed. No mutation ranking or proposed sequence output. Aggregate correlations cannot by themselves validate causal disentanglement; lack of correlation cannot prove independence.

If the public release is inaccessible or only source-inferred energies can be materialized, preserve a blocked/descriptive result and investigate the next public measured-control source. Do not change the frozen original holdout, V5/V6 gates, or the concurrent structure gate.
