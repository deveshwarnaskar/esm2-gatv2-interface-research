# V49 RA-SACT limitations

## Scientific limitations

1. **Positive sequence-transfer evidence is still concentrated in JUN/bZIP.** RA-SACT preserves a significant gain there. SH3 and the independent cyclin/SCAPER confirmation both reject the sequence channel, so the data support regime dependence rather than a universal sequence benefit.

2. **The independent confirmation is orthogonal and fallback-only.** The cyclin/SCAPER run is genuinely preregistered, non-sensitive, and independent on this safe branch, but its mutable object is a 13-residue docking peptide rather than a full folded protein. It confirms the protection policy, not a second independent sequence-aware gain.

3. **The cyclin sequence representation is an outcome-independent proxy.** The preregistration used reviewed canonical full-length human UniProt cyclin sequences, while the experimental assay used truncated constructs. This was frozen before scoring and must not be replaced post hoc.

4. **The reliability gate is empirically motivated, not a new statistical theorem.** Mantel testing, target/source selection, mixture gating, sequence-similarity priors, and negative-transfer avoidance all predate V49.

5. **The final predictor is intentionally simple and non-parametric.** Publication novelty comes from the access regime, conservative policy, controlled evidence and reproducibility rather than architectural complexity.

6. **Sequence representation is simple.** Validated SACT uses normalized unit-cost Levenshtein distance. Earlier ESM-2 experiments did not establish a robust universal upgrade and are not part of the validated core.

7. **Calibration-panel design matters.** Frozen source-derived calibration rules and strict calibration/evaluation separation were used. Robustness to arbitrary target calibration designs is not established.

8. **Cross-system scores are not directly comparable.** JUN, SH3 and cyclin/SCAPER differ in mutation geometry, context count and assay structure.

9. **Worldwide novelty is not certified.** ProteinNPT, METALIC, PRIMO, FSFP, SynFit, multi-source DMS transfer, collaborative filtering and generic gating literature occupy nearby territory.

10. **The protected original final holdout remains sealed.** No manuscript claim should imply success on it.

11. **Legacy project branding overstates the validated component list.** ESM-2, GATv2 and RFdiffusion were explored historically but are not components of validated V49.

## Independent-evidence caveats

- BindingGYM failed frozen geometry qualification before outcome inspection.
- KRAS failed its frozen `>=3000` exact shared-mutation criterion at `2797` before outer scoring; the threshold was not relaxed, and prior KRAS project use was later found.
- Cyclin/SCAPER passed prospectively with `245` complete substitutions, `12` calibration mutations and `233` evaluation mutations.
- Its source-only gate was ineligible (`rho=0.0737910`, `p=0.2881424`); RA-SACT returned ACST exactly at Spearman `0.8579109`, while SACT scored `0.7843338`.
- Conservative residue-position block 95% CI for independent RA-SACT Spearman: `[0.7009345,0.9147949]`.
- This independently supports negative-transfer protection, not independent sequence-gain generalization.

## Engineering limitations

- requires several sufficiently complete sibling/context landscapes and a small target calibration panel;
- source-only sequence/landscape association may have low power with few contexts;
- exact source provenance/hash pinning is important;
- current implementation is research code spread across historical experiment scripts;
- the cyclin confirmation imports the historical V49 module chain and therefore heavier dependencies than the mathematical policy itself requires;
- exact historical operator semantics must be preserved for reproduction.

## Highest-value next evidence, not a submission blocker

The highest-value follow-up is a second preregistered independent **full-protein** family with matched partner representations, ideally one where the sequence-aware branch is source-only eligible and shows a positive matched advantage.

That would strengthen generality, but it is not permission to change V49 based on the current result.

## Packaging work remaining

- consolidate RA-SACT into one exact-output-tested reference module;
- generate manuscript figures only from committed results;
- retain per-context heterogeneity and negative checkpoints;
- obtain a human/systematic literature review of the narrow novelty claim.

These are manuscript-strengthening tasks, not authorization for V50.
