# V19 experimental-residual target-switch development gate — result — 2026-10-10

**Status: `V19_EXPERIMENTAL_RESIDUAL_GATE_FAIL`. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The protocol was frozen and pushed at commit `719369fe6793482313822d1b1b4ac9ee332c7b8f` before this fit. Source: GEO GSE306110 Table S1, SHA256 `fc83694a9197a92f4335dce4819d866346d726dbffbc5cdf27693a26a44ac9c2`.

After source QC and the preregistered 54-partner completeness rule, **4,717 exact single-AA mutation identities** had all 54 partner contexts.

Partner-macro metrics (54 leave-one-partner-out folds; lower RMSE/MAE is better):

- A frozen individual-model mutation effect baseline: RMSE **0.569649**, MAE **0.362508**, Spearman **0.42978**.
- B target-independent mutation calibration: RMSE **0.565084**, MAE **0.355693**, Spearman **0.39436**.
- C ESM2-partner experimental-residual term: RMSE **0.587263**, MAE **0.386766**, Spearman **0.34945**.
- D target-shuffled residual control: RMSE **0.607133**, MAE **0.396373**, Spearman **0.33359**.

C was worse than B by **+0.022179 RMSE** on average. The deterministic 20,000-partner bootstrap 95% interval for `C-B` was **[+0.008905, +0.035620]**, entirely on the wrong side of zero. C beat B in only **14/54 = 25.93%** of held-out partners. Relative RMSE change was **-3.92%** (worse).

Therefore four of five advancement checks failed. The shuffled control was worse still, showing partner mapping carries information, but the fixed 8-D ESM2/ridge residual realization does not generalize well enough to justify integration.

This failure rejects only the **experimental-residual successor realization** frozen here. It does not erase the broader V19 specificity-coupled likelihood kernel, whose originally intended measured target-alternative objective has still not been fit directly. The bZIP54 full interaction matrix now provides exactly that missing measured multi-target signal, so the next successor may test the original V19 coupling on a separately frozen normalized amino-acid/target-choice endpoint. It must not retune this residual gate.

Raw result: `results/v19_residual_gate_20261010/result.json`.
