# V49 RA-SACT limitations

## Scientific limitations

1. **Positive sequence-transfer evidence is concentrated in JUN/bZIP.** RA-SACT preserves a significant gain there, but SH3 rejects the sequence channel and shows that always-on sequence transfer can be harmful.

2. **A genuinely independent non-sensitive confirmation is still missing on this safe publication branch.** SH3 is part of the frozen development/protection protocol and must not be described as an external validation family. BindingGYM was screened outcome-blind and failed geometry eligibility before outcome inspection, so it is not performance evidence.

3. **The reliability gate is empirically motivated, not a new statistical theorem.** Mantel testing, target/source selection, mixture gating, sequence-similarity priors, and negative-transfer avoidance all predate V49.

4. **The final predictor is intentionally simple and non-parametric.** Publication novelty must therefore come from the access regime, conservative policy formulation, controlled evidence, and reproducibility rather than architectural complexity.

5. **Sequence representation is simple.** The validated SACT branch uses normalized unit-cost Levenshtein distance. Earlier ESM-2 experiments did not establish a robust universal upgrade and are not part of the validated core.

6. **Calibration-panel design matters.** Frozen source-derived calibration rules and strict calibration/evaluation separation were used. Robustness to arbitrary target calibration designs is not established.

7. **Cross-system score magnitudes are not directly comparable.** JUN and SH3 differ in number of contexts, mutation geometry, and assay structure. Their value is to demonstrate opposite transfer regimes under the frozen policy, not to compare absolute difficulty.

8. **Worldwide novelty is not certified.** ProteinNPT, METALIC, PRIMO, FSFP, SynFit, multi-source DMS transfer, collaborative-filtering work, and generic sequence-similarity mixture/gating literature occupy nearby territory.

9. **The protected original final holdout remains sealed.** No manuscript claim should imply that V49 has already succeeded on it.

10. **Legacy project branding overstates the validated component list.** ESM-2, GATv2 and RFdiffusion were explored historically, but they are not components of the validated V49 predictor.

## Engineering limitations

- requires several sufficiently complete sibling/context mutation landscapes;
- requires a small target-specific calibration panel;
- source-only sequence/landscape association tests may have low power with very few contexts;
- exact source provenance and hash pinning are important for reproducibility;
- the current implementation is research code distributed across historical experiment scripts rather than one clean standalone library;
- score reproducibility currently depends on preserving historical operator semantics exactly.

## Interpretation limitations from the ablation

- JUN does not demonstrate that the regime gate itself improves scores because all frozen folds take the sequence-aware branch; it demonstrates that the sequence channel is useful when the gate admits it.
- SH3 is the key evidence that the conservative gate matters: always-on SACT and sequence-only transfer are both significantly worse than the experimental-only fallback.
- the mechanism evidence supports negative-transfer avoidance, not universal superiority over ACST.

## Smallest missing evidence for publication readiness

The highest-value remaining scientific item is:

> one genuinely independent, non-sensitive dataset/family that satisfies the same fixed-mutable-protein, multiple sibling-context, unseen-context, sparse-target-calibration geometry, with protocol and qualification frozen before any target outer score is inspected.

A valid confirmation may show either:

- the sequence branch activates and improves over matched experimental-only transfer; or
- the gate rejects sequence transfer prospectively and the exact fallback behaves as preregistered.

The architecture must not be changed based on that result.

## Packaging improvements that do not change the architecture

- consolidate frozen RA-SACT into one reference module with exact-output regression tests against archived scripts;
- generate manuscript figures only from committed result files;
- retain per-context success/failure heterogeneity in supplementary material;
- conduct an external human/systematic literature review of the narrow novelty claim;
- preserve all negative checkpoints and failed variants as research-history evidence.

These are evidence/packaging tasks, not authorization for V50 architecture search.