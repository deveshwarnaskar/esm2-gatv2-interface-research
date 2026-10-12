# Cover letter — Bioinformatics Advances

**Manuscript:** “RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion”  
**Article type:** Original Article  
**Category:** Sequence Analysis

Dear Editors,

Please consider our manuscript, “RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion,” for publication as an Original Article in *Bioinformatics Advances*.

The manuscript studies a narrow low-shot transfer problem that arises when mutation-response landscapes are available for several related interaction contexts, but a newly encountered context can be measured only at a small calibration panel. We introduce RA-SACT, a non-parametric policy that uses source data to determine whether an auxiliary partner-sequence cue is reliable enough to use. If the source-only reliability test fails, RA-SACT returns the matched experimental-only predictor exactly; if it passes, sequence-aware transfer is still used only when source-only inner validation prefers it.

The central result is regime dependence rather than universal superiority. In JUN/bZIP, RA-SACT preserves a statistically supported sequence-aware improvement over the matched experimental-only transfer method. In MYO3 SH3, always-on sequence transfer is harmful, while RA-SACT rejects the sequence channel and exactly recovers the stronger experimental-only predictor. A prospectively frozen independent cyclin/SCAPER analysis confirms the conservative fallback branch before target outer scoring: RA-SACT returns ACST exactly at Spearman 0.8579, while the rejected sequence-aware expert reaches 0.7843. Frozen ablations and exact-regression tests support the proposed mechanism and reproducibility.

We have deliberately kept the novelty claim narrow. We do not claim invention of few-shot protein-fitness prediction, DMS transfer, protein language models, sequence-similarity weighting, generic source selection, mixture-of-experts gating, or negative-transfer avoidance. The potentially distinctive contribution is the complete access regime and conservative policy: measured sibling-context landscapes, a wholly unseen context with sparse calibration, source-only assessment of sequence/landscape reliability, and exact experimental-only fallback under strict target outer-score isolation. A fresh literature review, including recent 2026 work, did not identify an exact formulation collision, although we do not present this as proof of worldwide novelty.

The study uses previously published public biological measurements. The validated RA-SACT core is computational and non-parametric; no new wet-lab experiments are claimed. The repository preserves the frozen implementation, regression tests, workflow provenance, negative qualification attempts, source hashes, and submission evidence package. The original protected holdout from the broader research programme remained sealed throughout V49 development and validation.

Generative AI tools, including OpenAI ChatGPT, were used as research-assistance tools for literature-search triage, code/documentation drafting, consistency checking, figure-packaging assistance, and language editing. AI systems are not listed as authors and were not treated as primary evidence sources. Scientific claims and numerical results were checked against the frozen repository evidence and primary literature. A corresponding disclosure is included in the manuscript.

We believe the manuscript is suited to *Bioinformatics Advances* because it presents a reproducible computational method for molecular-level mutation-response prediction, evaluates it on real biological datasets, and emphasizes transparent controls against data leakage and negative transfer.

The manuscript is not under consideration elsewhere and has not been published as a journal article. [Confirm or edit this sentence before submission if a preprint is posted.] All authors have approved the manuscript and agree with its submission. [Confirm after final author list is fixed.]

Thank you for your consideration.

Sincerely,

[Corresponding author name]  
[Affiliation]  
[Email]