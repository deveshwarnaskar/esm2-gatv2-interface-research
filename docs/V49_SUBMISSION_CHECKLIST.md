# V49 RA-SACT submission checklist

**Packaging reconciliation:** 2026-10-13  
**Current status:** **A — PUBLICATION-CANDIDATE** under the narrow claim boundary.

## Scientific status

- [x] V49 architecture frozen.
- [x] All ten frozen R1 integrity conditions pass.
- [x] Original protected final holdout remains sealed.
- [x] Positive sequence-aware regime demonstrated in JUN/bZIP.
- [x] Negative-transfer regime demonstrated in MYO3 SH3.
- [x] Frozen mechanism ablation completed without post-hoc tuning.
- [x] Historical SH3 reference equivalence preserved (`8/8` byte-equal targets).
- [x] Outcome-blind BindingGYM qualification failure preserved.
- [x] Frozen pristine KRAS qualification abort preserved without threshold relaxation.
- [x] Later KRAS six-partner analysis explicitly labeled retrospective stress-test evidence.
- [x] Independent non-sensitive cyclin/SCAPER confirmation preregistered before outcome access.
- [x] Cyclin/SCAPER independent confirmation completed successfully.
- [x] ATGL and stricter exact-construct cyclin qualification failures preserved without rule weakening.
- [x] Current decision: **A — PUBLICATION-CANDIDATE**.
- [x] No V50 architecture search authorized.

## Claim discipline

- [x] Do not claim first few-shot protein-fitness method.
- [x] Do not claim first DMS-transfer method.
- [x] Do not claim first collaborative-filtering or mixture-of-experts protein method.
- [x] Do not claim sequence similarity, gating, KNN, ridge, calibration, or negative-transfer avoidance as new primitives.
- [x] Do not describe GATv2, ESM-2, RFdiffusion, or ProteinMPNN as components of the validated final core.
- [x] Use narrow formulation/policy claim from `docs/V49_PAPER_CLAIM_BOUNDARY.md` and the reconciled snapshot.
- [x] Describe cyclin/SCAPER as orthogonal motif-level fallback confirmation, not identical-domain replication.
- [x] Describe KRAS as retrospective stress-test evidence, not pristine independent validation.
- [x] State that worldwide novelty is not proven by literature search.
- [x] State the exact frozen calibration semantics: centered ACST matching; raw/uncentered SACT matching.

## Manuscript/evidence package

- [x] `docs/V49_MANUSCRIPT_DRAFT.md`
- [x] `docs/V49_MANUSCRIPT_FINALIZATION_ADDENDUM_20261012.md`
- [x] `docs/V49_MANUSCRIPT_BIOINFORMATICS_ADVANCES_20261012.md`
- [x] `docs/V49_COVER_LETTER_BIOINFORMATICS_ADVANCES_20261012.md`
- [x] `docs/V49_VENUE_DECISION_20261012.md`
- [x] `docs/V49_SYSTEMATIC_NOVELTY_REVIEW_20261012.md`
- [x] `docs/V49_REFERENCE_VERIFICATION_20261012.md`
- [x] `docs/V49_SOFTWARE_AND_RESEARCH_READINESS_20261013.md`
- [x] `docs/V49_FINAL_ARCHITECTURE.md`
- [x] `docs/V49_ARCHITECTURE_DIAGRAM.mmd`
- [x] `docs/V49_EVIDENCE_TABLE.md` — reconciled 2026-10-12.
- [x] `docs/V49_RESULTS_TABLE.csv`
- [x] `docs/V49_NOVELTY_AUDIT.md`
- [x] `docs/V49_LITERATURE_REFRESH_20261012.md`
- [x] `docs/V49_LIMITATIONS.md`
- [x] `docs/V49_REPRODUCTION_GUIDE.md`
- [x] `docs/V49_PAPER_CLAIM_BOUNDARY.md`
- [x] `docs/V49_PUBLICATION_READINESS_DECISION.md` — reconciled 2026-10-12.
- [x] `docs/V49_FIGURE_TABLE_PLAN.md`
- [x] `docs/V49_SUBMISSION_SNAPSHOT_20261012.md`
- [x] `docs/V49_SUBMISSION_TABLES_20261012.md`
- [x] `docs/V49_PUBLICATION_FIGURE_MANIFEST_20261012.md`

## Figures and tables

- [x] Figure 1: RA-SACT architecture diagram rendered to vector SVG and PDF.
- [x] Figure 2: JUN/SH3/cyclin/KRAS cross-regime performance rendered.
- [x] Figure 3A: JUN mechanism ablation rendered.
- [x] Figure 3B: SH3 mechanism ablation rendered.
- [x] Figure 4: protocol-freeze / leakage-barrier chronology rendered.
- [x] Table 1: dataset/access geometry completed in `docs/V49_SUBMISSION_TABLES_20261012.md`.
- [x] Table 2: primary quantitative results completed.
- [x] Table 3: closest prior-art comparison completed.
- [x] Supplementary negative-checkpoint map completed.
- [x] Reproducibility/provenance table completed.
- [x] Local figure hashes recorded in `docs/V49_PUBLICATION_FIGURE_MANIFEST_20261012.md`.
- [x] Canonical GitHub Actions figure render succeeded: run `38224250929`, artifact `11734719500`, digest `sha256:e241bbecb2028e034fed0138c4edb6bb0e8384f26216a91742a3eac14dd671f7`.

All figures are generated from frozen aggregate evidence only and do not tune or change scientific decisions.

## Software/reproducibility

- [x] canonical frozen architecture branch recorded.
- [x] workflow run IDs and artifacts recorded.
- [x] source hashes and qualification rules recorded.
- [x] historical V37 verification repair documented as verification-only.
- [x] independent cyclin workflow verifies preregistration ancestry before scoring.
- [x] frozen RA-SACT operators consolidated into `src/v49_ra_sact_reference.py`.
- [x] exact-regression tests compare the reference module to archived V25/V36/V49 behavior.
- [x] reference-module CI run `38140133160`, job `114472131962`, concluded `success` with `6 passed`.
- [x] minimal NumPy-only runtime requirements added in `requirements-ra-sact.txt`.
- [x] reviewer-facing synthetic end-to-end API demo added in `examples/v49_ra_sact_synthetic_demo.py`.
- [x] lightweight smoke tests isolated from the historical Torch-dependent test harness in `lightweight_tests/test_v49_ra_sact_lightweight.py`.
- [x] lightweight quickstart added in `docs/V49_LIGHTWEIGHT_SOFTWARE_QUICKSTART_20261013.md`.
- [x] dedicated NumPy-only CI run `38298339635`, job `114974811589`, concluded `success`; compile, smoke tests and synthetic demo all passed.
- [x] final figure renderer updated for reconciled JUN/SH3/cyclin/retrospective-KRAS evidence.
- [x] final figure renderer executed successfully in CI on the submission branch.
- [ ] create the immutable final release/tag after human/domain-expert literature sign-off and final author metadata confirmation.

## Literature/references

- [x] exact-mechanism internal literature audit completed.
- [x] cross-check includes ProteinNPT, METALIC, PRIMO, FSFP, multi-source DMS transfer, SynFit, collaborative filtering, and source-selection/gating literature.
- [x] bounded 2026-10-12 refresh checked additional 2026 neighboring mutation-aware few-shot, landscape, ESM-2 benchmark, and molecular-transfer work without identifying an exact formulation collision.
- [x] targeted 2026-10-13 exact-mechanism refresh checked sibling/related DMS transfer, sparse target adaptation, mutation-landscape prediction and negative-transfer language; no exact full RA-SACT access-regime collision identified.
- [x] submission-facing systematic novelty review completed in `docs/V49_SYSTEMATIC_NOVELTY_REVIEW_20261012.md`.
- [x] core references verified against primary/official records in `docs/V49_REFERENCE_VERIFICATION_20261012.md`.
- [x] venue reference style selected: Bioinformatics Advances / OUP author-year, <=50 references.
- [ ] obtain a human/domain-expert sign-off on the narrow novelty review before journal submission.

## Venue and formatting

- [x] primary venue selected: **Bioinformatics Advances**.
- [x] article type selected: **Original Article**.
- [x] primary category selected: **Sequence Analysis**.
- [x] abstract rewritten to satisfy the <=200-word venue limit.
- [x] keywords limited to five.
- [x] figure/table package fits current venue limits.
- [x] venue-specific manuscript draft created.
- [x] venue-specific cover letter created.
- [x] generative-AI disclosure included in both manuscript and cover letter, consistent with current journal policy.
- [ ] fill final author names, affiliations, corresponding-author email, funding, conflict-of-interest, and CRediT contributions from the actual submitting authors.

## Reporting

- [x] negative and aborted experiments remain preserved.
- [x] calibration/evaluation separation explicitly documented.
- [x] no target outer outcomes used for gate/model selection.
- [x] cyclin representation mismatch is reported as a limitation rather than repaired post hoc.
- [x] Data Availability statement drafted with public dataset DOI/PMCID/provenance hashes in `docs/V49_SUBMISSION_STATEMENTS.md`.
- [x] Code Availability statement drafted; final immutable release identifier remains pending.
- [x] computational-resource statement drafted for the final non-parametric method and reproduction workflows.
- [x] explicit statement drafted that no new wet-lab experiment is claimed by this computational study.

## Final external blockers before formal submission

The scientific/computational package, reviewer-facing lightweight software path, and venue-specific drafting are complete. The remaining items require information or validation that cannot be truthfully manufactured by the repository workflow:

1. **Human/domain-expert literature sign-off** on the narrow novelty claim.
2. **Author metadata and declarations**: final author list, affiliations, corresponding-author contact, funding, conflicts and contribution statements.
3. **Immutable final release/tag** after items 1–2 are confirmed and the submitted text is frozen.

These are submission-governance steps, not authorization to change V49 architecture, thresholds, folds, grids, datasets, calibration budgets, or already-observed scientific results.

## Final decision rule

Do not change architecture or scientific thresholds based on manuscript aesthetics, reviewer preference, or any currently observed outer score. Any future new dataset must be treated as replication/follow-up evidence, not as permission to retune V49 on existing results.
