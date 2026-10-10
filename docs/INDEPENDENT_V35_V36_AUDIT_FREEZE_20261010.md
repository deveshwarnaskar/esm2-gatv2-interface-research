# Independent V35/V36 audit and matched-control diagnostic freeze

Own branch: `research/independent-v35-v36-audit-20261010`, based on independent Hsp90 result commit `239b04d095a0ad9955480816372133a461128536`. No concurrent branch or previous result is altered. All remote branch heads were inspected; the snapshot is in `audit_sources/v35_v36/remote_heads_20261010.json`.

This is an independent source/arithmetic audit. V36's published JUN outer scores at `28b1d113ed1989dbabc53855cc1093c802fd6e46` have already been read. Any additional JUN control scoring below is a **retrospective diagnostic**, not a prospectively independent confirmation. V35 remains at its implementation checkpoint `008ad5f494b30ed7cb6237c9e4e5b1dc6595af58` in this snapshot. V37 SH3 has separately frozen at `096b428756dbb3baf7fe40f391ecf607467569be`.

## Confirmed control mismatch

V25 uses calibration-centered squared distance:

\[
d_c(t,h)=|C|^{-1}\sum_{j\in C}\{(Y_{tj}-\bar Y_{tC})-(Y_{hj}-\bar Y_{hC})\}^2,
\quad w_t\propto\exp(-\kappa d_c(t,h)).
\]

V36 uses raw calibration distance:

\[
d_r(t,h)=|C|^{-1}\sum_{j\in C}(Y_{tj}-Y_{hj})^2
=d_c(t,h)+(\bar Y_{tC}-\bar Y_{hC})^2,
\quad w_t\propto\exp(-d_r(t,h)/\tau-\beta d_{seq}(t,h)).
\]

V25's multiplier grid is `{0.1,1,10,100}`; V36's effective multiplier grid is `{0.01,0.1,1,10}`. Thus V36 changes both centering and calibration strength as well as adding sequence. Its frozen claim that beta=0 exactly reduces to V25 is false. Exact pinned source functions give query predictions 5 versus approximately 3.72e-43 on the synthetic counterexample in `audit.py`. This proves operator nonequivalence, not that V36's observed improvement is caused by either change.

V36's literal empirical promotion gate is preserved. Selecting beta>0 on inner scores does not substitute for a matched outer beta=0 ablation. The public result does not report that ablation.

## Additional diagnostic, frozen before computing additional outer scores

Run only after recovering the exact JUN source workbook hash. Both arms use **V36's raw-MSE operator, identical TAUS, same folds, source landscapes, source-only variance anchors, metadata and support access**:

1. Full V36: tau `{0.1,1,10,100}`, beta `{0,0.5,1,2,4,8,16}`; exact original inner selection and tie order.
2. Matched beta=0: the four `(tau,0)` candidates; identical leave-one-training-partner-out inner selection and tie order.

No parameter retuning or fallback. Reproduce all original V36 selected pairs and each per-partner metric within 1e-12 before accepting the diagnostic. Keep all failures. Primary comparison: mean partner Spearman difference on all 52 partners, with 20,000 paired partner resamples, seed 20261010, percentile 95% CI. Diagnostic PASS requires reproduction, positive V36 absolute CI lower bound, positive matched difference CI lower bound, at least 31/52 wins, and measured 12-support/282-query disjointness. Report all three metrics (Spearman, centered RMSE, top-10 overlap), all partner values and fold selections. This only resolves development-set attribution; it cannot establish fresh-family generalization or worldwide novelty.

## Data and execution boundaries

Bendel et al., DOI [10.1038/s41467-024-53195-4](https://doi.org/10.1038/s41467-024-53195-4), GEO GSE245326; physical partner table from `gdiss/JUN_specificity@7f8eb6e6a55da5c96be49082e0ac23179db809e3`, `000-data/TableS1_wt_partners_barcodes.txt`.

Mandatory source SHA-256:

- JUN source workbook: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`.
- Partner table: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.

Use the exact existing loader and float32-to-float64 conversion. No substituted energy column or alternate cohort. Source acquisition failures must be reported as BLOCKED, without fabricated biological predictions. Existing V19 source is bundled only as a loader dependency; no V19 main/confirmation is rerun. The original protected final holdout stays sealed. Public source scripts are pinned separately from all active implementation paths.

V37 uses **centered** distance and the original multiplier grid. Its beta=0 assertion is correctly matched to V26, but it does not exactly replicate V36's raw calibration operator. It tests a related sequence-prior variant across families.
