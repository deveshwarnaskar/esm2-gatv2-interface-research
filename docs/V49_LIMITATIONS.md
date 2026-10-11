# V49 RA-SACT limitations

## Scientific limitations

1. **Positive sequence-transfer evidence is still concentrated in JUN/bZIP.** RA-SACT preserves a significant gain there. SH3 and the independent cyclin/SCAPER confirmation both reject the sequence channel, so the data support regime dependence rather than a universal sequence benefit.

2. **The new independent confirmation is orthogonal and fallback-only.** The cyclin/SCAPER run is genuinely preregistered, non-sensitive, and independent on this safe branch, but its mutable object is a 13-residue docking peptide rather than a full folded protein. It confirms the protection policy, not a second independent sequence-aware gain.

3. **The cyclin sequence representation is an outcome-independent proxy.** The preregistration used reviewed canonical full-length human UniProt cyclin sequences, while the experimental assay used truncated constructs. The representation was frozen before scoring and must not be replaced post hoc. This weakens biological identity matching even though the policy test remains valid.

4. **The reliability gate is empirically motivated, not a new statistical theorem.** Mantel testing, target/source selection, mixture gating, sequence-similarity priors, and negative-transfer avoidance all predate V49.

5. **The final predictor is intentionally simple and non-parametric.** Publication novelty comes from the access regime, conservative policy formulation, controlled evidence, and reproducibility rather than architectural complexity.

6. **Sequence representation is simple.** The validated SACT branch uses normalized unit-cost Levenshtein distance. Earlier ESM-2 experiments did not establish a robust universal upgrade and are not part of the validated core.

7. **Calibration-panel design matters.** Frozen source-derived calibration rules and strict calibration/evaluation separation were used. Robustness to arbitrary target calibration designs is not established.

8. **Cross-system score magnitudes are not directly comparable.** JUN, SH3 and cyclin/SCAPER differ in mutation geometry, number of contexts and assay structure. Their role is to test the same policy under different transfer regimes, not to compare absolute task difficulty.

9. **Worldwide novelty is not certified.** ProteinNPT, METALIC, PRIMO, FSFP, SynFit, multi-source DMS transfer, collaborative-filtering work, and generic sequence-similarity mixture/gating literature occupy nearby territory. The claim must remain narrow.

10. **The protected original final holdout remains sealed.** No manuscript claim should imply success on that holdout.

11. **Legacy project branding overstates the validated component list.** ESM-2, GATv2 and RFdiffusion were explored historically, but they are not components of the validated V49 predictor.

## Independent-evidence caveats

- BindingGYM failed the frozen shared-geometry qualification before outcome inspection; it supplies no performance evidence.
- The new KRAS cycle failed its frozen `>=3000` exact shared-mutation criterion at `2797` before outer scoring. The threshold was not relaxed. Repository history also showed prior KRAS use, so it was not untouched external evidence for this package.
- Cyclin/SCAPER passed prospectively with `245` complete substitutions, `12` calibration mutations and `233` evaluation mutations.
- Cyclin/SCAPER's source-only gate was ineligible (`rho=0.0737910`, `p=0.2881424`) and RA-SACT returned ACST exactly at Spearman `0.8579109`; SACT alone scored `0.7843338`.
- The conservative residue-position block 95% CI for independent RA-SACT Spearman is `[0.7009345,0.9147949]`.
- This is strong independent evidence for negative-transfer protection but not for independent sequence-gain generalization.

## Engineering limitations

- requires several sufficiently complete sibling/context mutation landscapes;
- requires a small target-specific calibration panel;
- source-only sequence/landscape association tests may have low power with very few contexts;
- exact source provenance and hash pinning are important for reproducibility;
- the current implementation is research code distributed across historical experiment scripts rather than one clean standalone library;
- the cyclin confirmation currently imports the historical frozen V49 module chain, which pulls heavier dependencies than the policy itself mathematically requires;
- score reproducibility depends on preserving historical operator semantics exactly.

## Interpretation limitations from the ablation and independent test

- JUN does not demonstrate that the regime gate itself improves scores because all frozen folds take the sequence-aware branch; it demonstrates that the sequence channel is useful when admitted.
- SH3 demonstrates that always-on sequence use can harm performance under the frozen full-protein development protocol.
- The independent cyclin/SCAPER result strengthens the protection story because the gate rejected sequence transfer before B3 outer scoring and the sequence-aware expert was materially worse than the selected ACST path.
- RA-SACT is therefore best framed as a **reliability policy for heterogeneous transfer regimes**, not as a universally superior sequence model.

## Highest-value next evidence, not a submission blocker

The package now has the minimum independent non-sensitive confirmation previously missing. The highest-value follow-up would be:

> a second preregistered independent **full-protein** family with matched partner representations, ideally one where the sequence-aware branch is source-only eligible and then shows a positive matched advantage.

That would strengthen generality and the positive branch, but it is not permission to change V49 based on the current independent result.

## Packaging improvements that do not change the architecture

- consolidate frozen RA-SACT into one reference module with exact-output regression tests against archived scripts;
- generate manuscript figures only from committed result files;
- retain per-context success/failure heterogeneity in supplementary material;
- conduct an external human/systematic literature review of the narrow novelty claim;
- preserve all negative checkpoints and failed qualification attempts as research-history evidence.

These are manuscript-strengthening tasks, not authorization for V50 architecture search.
