# V49 RA-SACT figure and table plan

This plan converts only already-frozen results into manuscript visuals. It does not authorize retuning, re-splitting, new thresholds, or opening the protected holdout.

## Main Figure 1 — RA-SACT architecture

Source: `docs/V49_ARCHITECTURE_DIAGRAM.mmd`.

Panels:

- **A:** measured sibling/context mutation landscapes + sparse unseen-target calibration panel;
- **B:** experimental-only ACST selector;
- **C:** source-only sequence-vs-landscape reliability gate;
- **D:** sequence-calibrated SACT candidate family;
- **E:** conservative decision: SACT only if gate eligible and source-only inner score is strictly better; otherwise exact ACST fallback.

Key visual message: target evaluation outcomes never enter gating or model selection.

## Main Figure 2 — Cross-regime performance

Three grouped panels using committed aggregate values only.

### A. JUN/bZIP

Bars/points:

- ACST `0.6152611202`
- sequence-only `0.6285874740`
- RA-SACT `0.6309003079`

Annotation:

- RA-SACT minus ACST `+0.0156391877`
- paired 95% CI `[0.0081278630,0.0239528341]`
- wins `34/52`
- gate eligible `6/6`

### B. MYO3 SH3

Bars/points:

- SIMPLE_SELECTOR `0.7661099865`
- RA-SACT `0.7661099865`
- always-on SACT `0.7587466262`
- sequence-only `0.7562879555`

Annotation:

- gate ineligible `4/4`
- always-on SACT delta `-0.0073633603`, 95% CI `[-0.0116776316,-0.0031207827]`

### C. Independent cyclin/SCAPER B3

Bars/points:

- RA-SACT `0.8579108844`
- ACST `0.8579108844`
- SACT `0.7843338153`

Annotation:

- source-only gate `rho=0.0737910139`, `p=0.2881423715`
- gate ineligible before outer scoring
- conservative position-block RA-SACT 95% CI `[0.7009344892,0.9147948672]`

Key visual message: sequence-aware transfer helps in one regime and hurts in others; RA-SACT adapts without target outer-score access.

## Main Figure 3 — Mechanism ablation

Two panels.

### A. JUN ablation

- RA-SACT `0.6309003079`
- always SACT `0.6309003079`
- sequence-only `0.6285874740`
- ACST `0.6152611202`
- calibration-only `0.6128066686`
- consensus `0.6127009802`

Interpretation: sequence channel accounts for most of the positive gain; the regime gate is behaviorally inactive because all frozen folds already select SACT.

### B. SH3 ablation

- RA-SACT `0.7661099865`
- experimental-only `0.7661099865`
- gate removed `0.7648954116`
- calibration-only `0.7599612011`
- always SACT `0.7587466262`
- consensus `0.7576501350`
- sequence-only `0.7562879555`

Interpretation: sequence transfer is harmful; exact fallback is protective.

## Main Figure 4 — Evidence chronology / leakage barrier

Timeline diagram:

1. protocol freeze `341b9186...`;
2. V49 implementation milestone `836a42e6...`;
3. verified R1 PASS `72283a8...` / CI run `38077871933`;
4. frozen mechanism ablation run `38112886403`;
5. failed BindingGYM qualification before outcomes;
6. failed KRAS frozen qualification (`2797 < 3000`) without outer scoring;
7. cyclin/SCAPER preregistration commit `8a29a2a2...` before outcome workbook access;
8. successful independent run `38139315394`;
9. protected original final holdout remains sealed.

Key visual message: scientific choices precede outer outcomes.

## Main Table 1 — Dataset/access protocol

Columns:

- system
- mutable object
- number of contexts
- outer target rule
- calibration budget
- evaluation size
- partner representation
- gate outcome
- role in paper

Rows:

- JUN/bZIP
- MYO3 SH3
- cyclin/SCAPER B3

## Main Table 2 — Primary results

Use `docs/V49_RESULTS_TABLE.csv` as the authoritative machine-readable source.

Recommended compact rows:

- JUN RA-SACT vs ACST
- SH3 RA-SACT vs SIMPLE_SELECTOR
- SH3 always-on SACT vs SIMPLE_SELECTOR
- cyclin RA-SACT vs ACST
- cyclin SACT vs ACST

## Main Table 3 — Closest prior art and exact difference

Rows:

- ProteinNPT
- METALIC
- PRIMO
- FSFP
- multi-source DMS transfer
- SynFit
- collaborative-filtering mutation-effect work
- generic source-selection / mixture-of-experts literature

Columns:

- sparse target labels
- multi-task / multi-assay
- same fixed mutable object across sibling contexts
- unseen partner/context
- complete sibling landscapes
- tiny target calibration
- source-only reliability test
- exact experimental-only fallback
- collision assessment

Do not label any cell `novel` merely because the exact combination was not found. Use `not identified in reviewed method` or `established`.

## Supplementary Figure S1 — Failed/negative checkpoint map

Include:

- old Gate C negative result;
- SH3 always-on SACT negative transfer;
- ESM-2 SH3 prior non-upgrade;
- BindingGYM qualification failure;
- KRAS frozen qualification abort;
- other preserved negative architecture checkpoints.

Purpose: demonstrate that the final method was selected through controlled falsification rather than deletion of negative evidence.

## Supplementary Table S1 — Reproducibility/provenance

Include workflow run IDs, artifact IDs/digests, source-object hashes, freeze commits, scoring heads, and `protected_holdout_opened=false` fields.

## Plotting rules

- generate plots directly from committed CSV/JSON summaries;
- no manual value transcription in final figures where machine-readable results exist;
- show individual target/fold points whenever available, not only bars;
- use the same y-axis scale within directly compared panels;
- display confidence intervals and define whether they are paired, mutation bootstrap, or position-block bootstrap;
- label cyclin as `orthogonal motif-level independent confirmation`;
- never present cyclin as an RA-SACT-over-ACST gain because the two predictions are exactly equal by frozen fallback policy.
