# V49 RA-SACT limitations — 2026-10-11

## Scientific limitations

1. **The positive sequence-aware gain is currently concentrated in JUN/bZIP.** V49 preserves that gain, but SH3 and Rockefeller both reject the sequence channel. The data therefore support regime dependence, not a universal sequence benefit.

2. **Rockefeller confirms fallback behavior, not superiority over ACST.** On prospective C144, the gate was ineligible and RA-SACT returned ACST exactly. The external result is valuable as a negative-transfer avoidance test, but its RA-SACT-vs-ACST delta is necessarily zero.

3. **A genuine preregistration/implementation discrepancy exists in the historical SACT record.** The V49 freeze describes centered calibration MSE with a divisor-form SACT scale. The inherited JUN V36 executable uses raw/uncentered calibration MSE, while historical SH3 V37 uses centered calibration MSE but treats the first grid coordinate as a multiplier. The prospective Rockefeller scorer uses the centered/divisor form written in the freeze. These differences must remain disclosed; historical results must be reproduced from their archived executables rather than silently normalized after outcome access.

4. **The JUN policy-level conclusion is robust to the literal freeze wording, but exact predictions are not.** A post-hoc audit holding all other frozen choices fixed produced macro Spearman `0.6295146162` versus historical executable `0.6309003079`, with `0/52` byte-identical target predictions. Nevertheless all four frozen JUN R1 checks remained PASS, including a positive RA-SACT-minus-ACST 95% CI `[0.0055482403, 0.0231890106]` and `36/52` wins. This supports decision robustness, not implementation equivalence.

5. **The SH3 SACT parameterization discrepancy is masked by the final gate.** The V49 gate is ineligible in all four SH3 folds, so final RA-SACT predictions equal V26 SIMPLE_SELECTOR exactly regardless of the unused SACT candidate parameterization. Historical always-on V37 ablations must still use the archived multiplier-form operator.

6. **The exact reliability gate is empirically motivated, not a new statistical theorem.** Mantel testing, source selection, negative-transfer avoidance and mixture/gating concepts pre-exist V49.

7. **The final predictor is non-parametric and relatively simple.** This is a strength for auditability and small-data use, but it means publication novelty must come from the access regime, policy formulation and evidence rather than architectural complexity.

8. **Sequence distance is deliberately simple.** The validated sequence cue uses normalized unit-cost Levenshtein distance. V38 showed that an ESM-2 replacement did not produce a reliable SH3 upgrade; no claim is made that Levenshtein is a universally optimal partner representation.

9. **Calibration-panel selection can matter.** The experiments use frozen source-derived high-variance/support rules and strict calibration/evaluation separation. Performance under arbitrary wet-lab calibration designs is not established.

10. **The available interaction systems are heterogeneous.** JUN, SH3 and Rockefeller measure different biological response types and have different numbers of contexts, mutation geometries and metrics. Cross-system consistency supports the policy concept, but direct score magnitudes are not comparable across systems.

11. **Publication novelty is not certified.** The exact-mechanism audit and two targeted literature-review passes found no direct collision for the complete held-out-partner + tiny calibration + sibling-landscape completion + source-only reliability-switch formulation, but nearby work (ProteinNPT, METALIC, PRIMO, SynFit, FSFP, multi-source DMS transfer, leakage-controlled PPI predictors and generic source-selection methods) is substantial.

12. **No protected-PINDER confirmation has been used to tune V49.** The original protected holdout remains sealed. This preserves scientific validity but means no claim should imply that V49 has already succeeded on that holdout.

13. **The project name overstates the final component list.** ESM-2, GATv2 and RFdiffusion were explored during the research program, but the validated V49 core does not use them. The manuscript method section must describe the actual RA-SACT path rather than legacy project branding.

14. **The attempted KRAS confirmation is negative integrity evidence, not another validation.** A preregistered KRAS attempt required at least 3,000 mutations shared across six contexts but found only 2,797 and therefore aborted before target scoring. Repository history also showed prior KRAS use, so the family was not genuinely untouched for closing the independent-family gap. The threshold must not be relaxed post hoc.

## Engineering limitations

- V49 assumes access to several sufficiently complete sibling/context mutation landscapes.
- It assumes a small target calibration panel can be measured before predicting the rest of the target landscape.
- If too few source contexts exist, a source-only sequence-vs-landscape association test has low power and should not be overinterpreted.
- Exact source and outcome provenance matters; the Rockefeller pre-outcome SHA transcription failure demonstrated why hash-locking and staged integrity checks are necessary.
- The current reference implementation is research code organized through historical experiment scripts rather than a clean standalone package/API.
- A future reference package must explicitly separate the **canonical prospective centered/divisor formula** from **historical reproduction modes** for JUN V36 and SH3 V37; claiming one byte-equivalent historical SACT implementation would be incorrect.
- Shell workflows that pipe scientific runners through `tee` must use `set -o pipefail` or equivalent so a runner exception cannot be mislabeled as a successful step. This issue was observed in both the early ablation failure and the KRAS qualification abort.

## What would strengthen the manuscript without changing the architecture

- convert the frozen RA-SACT policy into one clean standalone reference module that exposes the canonical prospective formula while retaining explicit regression-tested historical reproduction modes;
- add publication figures generated only from committed results;
- complete bibliography-level reference verification and external expert review of the narrow novelty claim;
- report per-context failure/success heterogeneity, not only macro averages;
- report calibration-budget sensitivity only if prospectively defined from already-allowed development data, never using the prospective Rockefeller outer outcomes for tuning;
- keep all negative checkpoints, including the KRAS integrity abort, in the supplementary evidence map;
- retain the preregistration/implementation consistency audit as a reproducibility supplement rather than rewriting the historical freeze.

These are packaging/validation improvements. They are not permission to restart open-ended architecture search.
