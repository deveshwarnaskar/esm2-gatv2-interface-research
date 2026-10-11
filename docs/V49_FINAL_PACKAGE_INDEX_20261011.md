# V49 RA-SACT final package index — 2026-10-11

This is the entry point for the frozen V49 architecture/evidence/publication-preparation package.

## Final architecture

- `docs/V49_FINAL_ARCHITECTURE_20261011.md` — paper-facing method definition, system-specific historical implementation disclosure, equations, pseudocode, diagram and validated evidence.
- `docs/V49_REGIME_ADAPTIVE_SELECTOR_FREEZE_20261010.md` — original preregistered V49 R1 protocol frozen before outer scoring; preserved unchanged even where later audit found prose/executable mismatch.

## Evidence

- `docs/V49_FINAL_EVIDENCE_TABLE_20261011.md` — positive, negative and fallback evidence across JUN, SH3, ParE3/ParD3 and Rockefeller.
- `docs/FINAL_ROCKEFELLER_V49_RESULT_20261011.md` — prospective external C144 confirmation result.
- `results/final_rockefeller_v49_repair_20261011/result.json` — machine-readable prospective result.
- `docs/V49_FROZEN_MECHANISM_ABLATION_RESULT_20261011.md` — preserved successful pre-specified mechanism-ablation interpretation.
- `results/v49_frozen_mechanism_ablation_20261011/summary.json` — machine-readable frozen ablation summary.
- `docs/V49_PREREG_IMPLEMENTATION_CONSISTENCY_AUDIT_20261011.md` — post-hoc audit of the JUN centered-calibration freeze wording versus the historical executable.
- `results/v49_jun_centering_consistency_20261011/summary.json` — machine-readable compact fidelity-audit result.
- `docs/V49_KRAS_INDEPENDENT_CONFIRMATION_RESULT_20261011.md` — preserved preregistered KRAS qualification abort (`2,797 < 3,000` shared mutations; no target outer score) and prior-use audit.
- `docs/V49_EVIDENCE_INTEGRATION_STATUS_20261011.md` — reconciled branch/evidence/publication status after Rockefeller plus ablation integration.

## Publication preparation

- `docs/V49_MANUSCRIPT_DRAFT_20261011.md` — manuscript-preparation draft aligned with the implementation-fidelity disclosure and conservative claim boundary.
- `docs/V49_MANUSCRIPT_MECHANISM_ABLATION_ADDENDUM_20261011.md` — paper-facing frozen ablation subsection/table material.
- `docs/V49_FIGURE_TABLE_PLAN_20261011.md` — figure/table plan restricted to committed frozen evidence.
- `docs/V49_RESULTS_TABLE.csv` — consolidated machine-friendly JUN, SH3 and Rockefeller result table for paper figures/tables.
- `docs/V49_SYSTEMATIC_LITERATURE_REVIEW_PASS1_20261011.md` — first conventional literature-review pass for the narrow access-regime/mechanism claim.
- `docs/V49_SYSTEMATIC_LITERATURE_REVIEW_PASS2_20261011.md` — second targeted collision search covering current same-protein multi-partner, few-shot fitness, unseen-PPI and negative-transfer-aware methods.

## Novelty and claims

- `docs/V49_EXACT_MECHANISM_NOVELTY_AUDIT_20261011.md` — exact-mechanism audit including ProteinNPT, METALIC, PRIMO, SynFit, FSFP, multi-source DMS transfer, PPI mutation predictors and generic source-selection/gating limitations.
- `docs/V49_PAPER_CLAIM_BOUNDARY_20261011.md` — exact allowed/non-allowed manuscript claims, now including implementation-fidelity restrictions.
- `docs/V49_LIMITATIONS_20261011.md` — scientific, engineering and reproducibility limitations.

## Reproduction and audit trail

- `docs/V49_REPRODUCTION_GUIDE_20261011.md` — canonical historical V49, Rockefeller, consistency-audit and KRAS-abort workflow/run/artifact identifiers, expected outputs and non-retuning rules.
- `docs/FINAL_ROCKEFELLER_V49_PREOUTCOME_HASH_AMENDMENT_20261011.md` — transparent pre-outcome correction of the LY-CoV016 representation-hash transcription defect.
- `.github/workflows/v49_final_integrity_confirmation.yml` — executable historical V49 R1 audit.
- `.github/workflows/final_rockefeller_one_shot_repair.yml` — prospective Rockefeller confirmation repair workflow.
- `.github/workflows/v49_frozen_mechanism_ablation.yml` — executable pre-specified frozen mechanism-ablation diagnostic.
- `.github/workflows/v49_jun_centering_consistency_audit.yml` — post-hoc protocol-fidelity audit; it does not alter historical V49.

Canonical successful frozen-ablation run: `38112886403`; artifact `v49-frozen-mechanism-ablation`, ID `11691724459`, digest `sha256:6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`.

Canonical successful JUN consistency audit: run `38138146294`; artifact `v49-jun-centering-consistency-audit`, ID `11702212245`, digest `sha256:4f90dc7902038717ef340100b9e46819efbf62551706c02b0ab84472450d6c25`.

## Frozen status

- historical V49 R1: **PASS**
- literal-freeze centered JUN sensitivity: **all four JUN R1 checks PASS; predictions differ from historical executable**
- prospective Rockefeller confirmation: **PASS (fallback/protection behavior)**
- frozen mechanism ablation: **PASS**
- KRAS later confirmation attempt: **ABORT_INTEGRITY; no target outer score**
- final architecture identity: **RA-SACT**
- open-ended architecture search: **STOP**
- operator-level mathematical novelty: **NOT ESTABLISHED**
- narrow held-out-partner low-shot access regime: **POTENTIALLY DISTINCTIVE**
- historical formula uniformity across JUN/SH3/Rockefeller: **NOT TRUE; disclosed and audited**
- protected original PINDER holdout: **SEALED**
- current package status: **MANUSCRIPT-PREPARATION READY UNDER THE CONSERVATIVE CLAIM BOUNDARY, WITH THE IMPLEMENTATION-FIDELITY LIMITATION DISCLOSED**

The remaining work is publication packaging rather than architecture search: a clean reference package that separates the canonical prospective operator from explicit historical reproduction modes, frozen-result figures/tables, per-context supporting analyses already derivable from committed outputs, bibliography-level reference verification, and manuscript editing. None of these tasks may retune V49 using Rockefeller outer outcomes, relax the KRAS qualification failure, rewrite the historical V49 freeze, or open the original protected PINDER holdout.
