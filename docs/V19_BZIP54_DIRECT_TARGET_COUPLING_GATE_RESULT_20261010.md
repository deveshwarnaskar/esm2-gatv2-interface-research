# V19 direct measured target-coupling gate on bZIP54 — result — 2026-10-10

**Status: `V19_BZIP54_DIRECT_TARGET_COUPLING_GATE_FAIL`. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The corrected protocol was frozen before the protocol-conformant run. Source: pinned GSE306110 Table S1, SHA256 `fc83694a9197a92f4335dce4819d866346d726dbffbc5cdf27693a26a44ac9c2`. Cohort: **4,717** complete canonical single-AA mutation panels, each measured against all **54** partners, evaluated in **6** whole-bait held-out folds.

Primary bait-macro target-profile Spearman (higher is better):

- A target-independent normalized energy: **0.000000** by the frozen constant-profile convention.
- B target-aware scalar mutation scorer: **0.20391127667519063**.
- C V19 coupled normalized 20-AA energy: **0.18216243323007505**.
- D V19 coupled energy, MSE-only ablation: **0.18002062836055518**.

C minus A was **+0.18216243323007505**, with 20,000-bait-bootstrap 95% CI **[+0.13894834699625297, +0.22601283110908355]**. C beat A in **91.18%** of held-out baits. These checks passed strongly.

C minus B was **-0.021748843445115598**. The frozen tolerance required C to be within `0.02` Spearman of B, so C missed this threshold by only **0.0017488434451155976**, but it is still a formal failure. The paired bootstrap interval for C-B was **[-0.047782182604894786, +0.006152255843251515]**.

C minus D was **+0.002141804869519865**, satisfying the frozen positive-mean check, although its descriptive bootstrap interval **[-0.01585266411127891, +0.0210805434901279]** crosses zero.

Centered-profile RMSE was A `0.8014081786660587`, B `0.8038595958667643`, C `0.8006712618996116`, D `0.7957137139404521`. Descriptive measured-top-target top-1 accuracy was A `0.0153390`, B `0.0224645`, C `0.0242853`, D `0.0187946`.

Four of five frozen advancement checks passed. The only failed check was the within-0.02 comparison to scalar B. Therefore the gate is recorded as FAIL and the threshold is not relaxed post hoc.

## Interpretation

This result does **not** reject the broader V19 normalized target-coupling principle. Unlike SR/SR2 and the earlier residual realization, the direct V19 energy recovered substantial target-ranking information while remaining tied to a normalized 20-AA design distribution, and it generalized far above the target-independent control across held-out baits. The remaining gap is narrow and specific: the unconstrained scalar transition scorer retains about `0.02175` bait-macro Spearman more target-ranking ability than the integrable amino-acid potential.

That failure points to a concrete successor mechanism rather than generic tuning: preserve the normalized 20-AA state-potential architecture, but recover useful pairwise mutation-transition information through an explicitly integrable projection/distillation mechanism. Any successor must be frozen separately and evaluated on new evidence; do not change width, epochs, thresholds, or loss weights on this bZIP54 endpoint and call it the same gate.

Raw result: `results/v19_bzip54_direct_target_coupling_gate_20261010/result.json`.
