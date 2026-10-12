# V49 manuscript finalization addendum — 2026-10-12

This addendum records the final submission-facing reconciliations after `docs/V49_MANUSCRIPT_DRAFT.md`. It does **not** change the frozen V49 method or primary conclusions. Its purpose is to keep the manuscript synchronized with evidence generated or reconciled after the original draft.

## 1. Retrospective KRAS stress test — supplementary Results paragraph

A retrospective six-partner KRAS stress test provides an additional check of the conservative branch of RA-SACT. Because KRAS had already appeared in earlier project work before V49, this analysis is not treated as untouched prospective validation. Using the previously established high-confidence shared-mutation cohort, each held-out partner fold used 19 source-selected calibration measurements and 333 disjoint evaluation measurements. The source-only reliability gate was ineligible in all six folds, so RA-SACT returned ACST exactly in every case. Macro Spearman was `0.7301910344` for both RA-SACT and ACST. Always-on SACT reached `0.7319669789`; its difference from ACST was `+0.0017759445` with paired 95% CI `[-0.0114790499,+0.0134739205]`. Thus KRAS does not provide a reliable positive sequence-transfer effect, but it extends the observed conservative-routing behavior to a third interaction family without changing any V49 threshold, grid, fallback rule, or protected-holdout status.

**Placement:** after the independent cyclin/SCAPER Results subsection, either as a short supplementary Results subsection or as one paragraph in the main text followed by full details in the supplement.

## 2. Reconciled mechanism-ablation provenance — Methods/Reproducibility note

The frozen V49 mechanism-ablation workflow completed successfully at run `38112886403` on head `763b054445b0ab2637a3a510a2aeadb9fe2642f3`; artifact id `11691724459`, artifact SHA-256 `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`. All ten predefined reproduction/sealing checks passed. The earlier SH3 reproduction failure was traced to an audit-helper transcription of the historical V37 calibration-weight operator and repaired at commit `a7025a5b0401677056015c3577dbb3599403ef8e`. The repair was verification-only: V49 predictions, folds, thresholds, candidate grids, calibration budgets, metrics, and protected-target policy were unchanged.

A subsequent SH3 reference-equivalence audit preserved byte-equal historical predictions for all eight SH3 targets (`8/8`) and recorded `architecture_changed=false`, `posthoc_tuning=false`, and `protected_holdout_opened=false`.

**Placement:** Reproducibility subsection or Supplementary Methods.

## 3. Updated Discussion sentence on cross-family evidence

Suggested replacement for any wording implying that the evidence consists only of JUN, SH3, and cyclin:

> Across the current evidence hierarchy, JUN provides the positive sequence-aware regime; SH3 demonstrates statistically supported negative transfer from always-on sequence weighting and exact protected fallback; the prospectively frozen cyclin/SCAPER experiment independently confirms fallback/protection on an orthogonal motif-level system; and a separately labeled retrospective KRAS six-partner stress test shows the same conservative rejection behavior across a third interaction family without adding a statistically reliable sequence-transfer gain.

## 4. Updated limitation wording

The positive sequence-aware evidence remains concentrated in JUN/bZIP. Neither the independent cyclin/SCAPER confirmation nor the retrospective KRAS stress test supplies a second statistically supported RA-SACT-over-ACST gain. Cyclin/SCAPER is additionally motif-level and uses preregistered canonical full-length cyclin representations rather than exact truncated assay constructs. These limitations should remain explicit in the abstract/discussion and should not be hidden by combining all evidence lines into a single aggregate superiority claim.

## 5. Updated novelty wording after 2026-10-12 refresh

A bounded literature refresh added 2026 neighbors in mutation-aware few-shot transfer, epistasis-aware landscape modeling, and large-scale ESM-2 DMS benchmarking. These works further invalidate broad claims around few-shot mutation prediction, landscape prediction, sequence representations, or transfer learning. The manuscript novelty language should therefore remain:

> RA-SACT is presented as a potentially distinctive operational policy for a narrowly defined low-shot sibling-context landscape-completion access regime, not as a newly invented general protein-modeling primitive. The distinctive hypothesis is the use of source-only evidence to decide whether an auxiliary partner-sequence cue should be admitted for an unseen context, with exact reversion to a matched experimental-only predictor when that cue is unsupported.

The repository literature audit did not identify an exact formulation collision, but the manuscript must state that this does not prove worldwide novelty.

## 6. Submission-facing evidence hierarchy

1. JUN/bZIP — primary positive sequence-aware development evidence.
2. MYO3 SH3 — primary negative-transfer/protection development evidence.
3. Cyclin/SCAPER — prospective independent fallback/protection confirmation.
4. KRAS — retrospective cross-family fallback/protection stress test.
5. BindingGYM, ATGL, pristine-KRAS qualification, and stricter exact-construct cyclin attempts — retained qualification failures/integrity evidence.

No item in this hierarchy authorizes V50 or retrospective tuning of V49.
