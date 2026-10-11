# V49 RA-SACT submission checklist

## Scientific status

- [x] V49 architecture frozen.
- [x] All ten frozen R1 integrity conditions pass.
- [x] Original protected final holdout remains sealed.
- [x] Positive sequence-aware regime demonstrated in JUN/bZIP.
- [x] Negative-transfer regime demonstrated in MYO3 SH3.
- [x] Frozen mechanism ablation completed without post-hoc tuning.
- [x] Outcome-blind BindingGYM qualification failure preserved.
- [x] Frozen KRAS qualification abort preserved without threshold relaxation.
- [x] Independent non-sensitive cyclin/SCAPER confirmation preregistered before outcome access.
- [x] Cyclin/SCAPER independent confirmation completed successfully.
- [x] Current decision: **A — PUBLICATION-CANDIDATE**.
- [x] No V50 architecture search authorized.

## Claim discipline

- [x] Do not claim first few-shot protein-fitness method.
- [x] Do not claim first DMS-transfer method.
- [x] Do not claim first collaborative-filtering or mixture-of-experts protein method.
- [x] Do not claim sequence similarity, gating, KNN, ridge, or calibration as new primitives.
- [x] Do not describe GATv2, ESM-2, RFdiffusion, or ProteinMPNN as components of the validated final core.
- [x] Use narrow formulation/policy claim from `docs/V49_PAPER_CLAIM_BOUNDARY.md`.
- [x] Describe cyclin/SCAPER as orthogonal motif-level fallback confirmation, not identical-domain replication.
- [x] State that worldwide novelty is not proven by literature search.
- [x] State the exact frozen calibration semantics: centered ACST matching; raw/uncentered SACT matching.

## Manuscript package

- [x] `docs/V49_MANUSCRIPT_DRAFT.md`
- [x] `docs/V49_FINAL_ARCHITECTURE.md`
- [x] `docs/V49_ARCHITECTURE_DIAGRAM.mmd`
- [x] `docs/V49_EVIDENCE_TABLE.md`
- [x] `docs/V49_RESULTS_TABLE.csv`
- [x] `docs/V49_NOVELTY_AUDIT.md`
- [x] `docs/V49_LIMITATIONS.md`
- [x] `docs/V49_REPRODUCTION_GUIDE.md`
- [x] `docs/V49_PAPER_CLAIM_BOUNDARY.md`
- [x] `docs/V49_PUBLICATION_READINESS_DECISION.md`
- [x] `docs/V49_FIGURE_TABLE_PLAN.md`

## Figures/tables still to render

- [ ] Figure 1: RA-SACT architecture diagram exported to vector/PDF/SVG.
- [ ] Figure 2: JUN/SH3/cyclin cross-regime performance.
- [ ] Figure 3: JUN and SH3 mechanism ablations.
- [ ] Figure 4: protocol-freeze / leakage-barrier chronology.
- [ ] Table 1: dataset/access geometry.
- [ ] Table 2: primary quantitative results.
- [ ] Table 3: closest prior-art comparison.
- [ ] Supplementary negative-checkpoint map.
- [ ] Reproducibility/provenance table.

All figures must be generated from committed machine-readable results without tuning or changing scientific decisions.

## Software/reproducibility

- [x] canonical frozen architecture branch recorded.
- [x] workflow run IDs and artifacts recorded.
- [x] source hashes and qualification rules recorded.
- [x] historical V37 verification repair documented.
- [x] independent cyclin workflow verifies preregistration ancestry before scoring.
- [x] frozen RA-SACT operators consolidated into `src/v49_ra_sact_reference.py`.
- [x] exact-regression tests compare the reference module to archived V25/V36/V49 behavior.
- [x] reference-module CI run `38140133160`, job `114472131962`, concluded `success`.
- [ ] tag/release the exact submission commit after manuscript figures are generated.

## Literature/references

- [x] exact-mechanism internal literature audit completed.
- [x] fresh cross-check includes ProteinNPT, METALIC, PRIMO, FSFP, multi-source DMS transfer, SynFit, collaborative filtering, and source-selection/gating literature.
- [ ] before journal submission, have a human/domain expert perform a conventional systematic database review of the narrow claim.
- [ ] resolve bibliography formatting and verify every DOI/title/author list against the final venue style.

## Reporting

- [x] negative and aborted experiments remain preserved.
- [x] calibration/evaluation separation explicitly documented.
- [x] no target outer outcomes used for gate/model selection.
- [x] cyclin representation mismatch is reported as a limitation rather than repaired post hoc.
- [ ] include a Data Availability statement with exact public dataset DOIs/PMCID and provenance hashes.
- [ ] include a Code Availability statement pointing to the frozen release/tag.
- [ ] include computational-resource statement for the final non-parametric method and reproduction workflows.
- [ ] include explicit statement that no new wet-lab experiments were performed by this computational study if that remains true at submission.

## Final decision rule

Do not change architecture or scientific thresholds based on manuscript aesthetics, reviewer preference, or any currently observed outer score. Any future new dataset must be treated as replication/follow-up evidence, not as permission to retune V49 on existing results.
