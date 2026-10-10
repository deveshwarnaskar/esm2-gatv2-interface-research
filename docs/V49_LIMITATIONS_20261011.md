# V49 RA-SACT limitations — 2026-10-11

## Scientific limitations

1. **The positive sequence-aware gain is currently concentrated in JUN/bZIP.** V49 preserves that gain, but SH3 and Rockefeller both reject the sequence channel. The data therefore support regime dependence, not a universal sequence benefit.

2. **Rockefeller confirms fallback behavior, not superiority over ACST.** On prospective C144, the gate was ineligible and RA-SACT returned ACST exactly. The external result is valuable as a negative-transfer avoidance test, but its RA-SACT-vs-ACST delta is necessarily zero.

3. **The exact reliability gate is empirically motivated, not a new statistical theorem.** Mantel testing, source selection, negative-transfer avoidance and mixture/gating concepts pre-exist V49.

4. **The final predictor is non-parametric and relatively simple.** This is a strength for auditability and small-data use, but it means publication novelty must come from the access regime, policy formulation and evidence rather than architectural complexity.

5. **Sequence distance is deliberately simple.** The validated SACT branch uses normalized unit-cost Levenshtein distance. V38 showed that an ESM-2 replacement did not produce a reliable SH3 upgrade; no claim is made that Levenshtein is a universally optimal partner representation.

6. **Calibration-panel selection can matter.** The experiments use frozen source-derived high-variance/support rules and strict calibration/evaluation separation. Performance under arbitrary wet-lab calibration designs is not established.

7. **The available interaction systems are heterogeneous.** JUN, SH3 and Rockefeller measure different biological response types and have different numbers of contexts, mutation geometries and metrics. Cross-system consistency supports the policy concept, but direct score magnitudes are not comparable across systems.

8. **Publication novelty is not certified.** The exact-mechanism audit found no direct collision for the complete held-out-partner + tiny calibration + sibling-landscape completion + source-only reliability-switch formulation, but nearby work (ProteinNPT, METALIC, PRIMO, SynFit, FSFP, multi-source DMS transfer and generic source-selection methods) is substantial.

9. **No protected-PINDER confirmation has been used to tune V49.** The original protected holdout remains sealed. This preserves scientific validity but means no claim should imply that V49 has already succeeded on that holdout.

10. **The project name overstates the final component list.** ESM-2, GATv2 and RFdiffusion were explored during the research program, but the validated V49 core does not use them. The manuscript method section must describe the actual RA-SACT path rather than legacy project branding.

## Engineering limitations

- V49 assumes access to several sufficiently complete sibling/context mutation landscapes.
- It assumes a small target calibration panel can be measured before predicting the rest of the target landscape.
- If too few source contexts exist, a source-only sequence-vs-landscape association test has low power and should not be overinterpreted.
- Exact source and outcome provenance matters; the Rockefeller pre-outcome SHA transcription failure demonstrated why hash-locking and staged integrity checks are necessary.
- The current reference implementation is research code organized through historical experiment scripts rather than a clean standalone package/API.

## What would strengthen the manuscript without changing the architecture

- convert the frozen RA-SACT logic into one clean standalone reference module while testing byte-equivalent predictions against the archived V49 scripts;
- add publication figures generated only from committed results;
- perform a conventional systematic literature/database review and expert check of the narrow novelty claim;
- report per-context failure/success heterogeneity, not only macro averages;
- report calibration-budget sensitivity only if prospectively defined from already-allowed development data, never using the prospective Rockefeller outer outcomes for tuning;
- keep all negative checkpoints in the supplementary evidence map.

These are packaging/validation improvements. They are not permission to restart open-ended architecture search.
