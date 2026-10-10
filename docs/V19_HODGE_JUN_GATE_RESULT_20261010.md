# V19 pairwise Hodge-projected successor — JUN gate result — 2026-10-10

**Status: `V19_HODGE_JUN_GATE_FAIL`. Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The frozen independent-source gate used 294 exact JUN single-AA substitutions with finite direct experimental `fitness` in all 52 quantified physical bZIP partner contexts. Six sorted-partner held-out folds were evaluated exactly under the frozen protocol.

Primary fold-macro target-profile Spearman: A target-independent = **0.000000**; B scalar ordered-transition scorer = **0.6023580066947413**; C original V19 state potential = **0.5475704567541303**; H Hodge-projected pairwise transition = **0.5385487528344671**.

H strongly beat target-independent A: H-A mean **+0.5385487528344671**, 20,000-panel bootstrap 95% **[+0.5252466661267683,+0.5513916558686968]**. But H did not recover the scalar transition capability. H-B was **-0.06380925386027426**, bootstrap 95% **[-0.07534712099125364,-0.05258452785876256]**. H also underperformed the original V19 C by **-0.009021703919663095**, bootstrap 95% **[-0.017947609599395304,-0.00011601068999026903]**, and beat C in only 3/6 held-out target folds.

Centered-profile RMSE: A `0.44845279554526013`, B `0.30289411544799805`, C `0.32406384497880936`, H `0.31954063723484677`. Descriptive held-fold top-target accuracy: A `0.1564625850340136`, B `0.5799319727891158`, C `0.5663265306122448`, H `0.5357142857142857`.

Parameter counts were A/C `5,057` and B/H `5,569`, so H had the same trainable-parameter count as scalar B. All advancement checks except H-vs-A failed. The Hodge successor is therefore stopped without retuning.

## Mechanistic interpretation

This result strengthens, rather than weakens, the narrow diagnosis from bZIP54. A target-aware scalar scorer that sees the ordered substitution `(w,m)` retains materially more target-specific mutation information than an integrable state-potential design head. Explicitly learning a pairwise edge field and then projecting it back to a conservative potential does not close that gap; the projection discards exactly the non-integrable/source-conditioned information that appears useful.

The next architecture, if pursued, must therefore let ordered source-to-destination mutation information participate **directly in the normalized generator**, rather than first forcing it through a state-potential projection. A separately frozen candidate may use a row-normalized target-conditioned amino-acid transport kernel that acts on the ProteinMPNN prior. That is a new mechanism and requires its own prior-art audit and independent-source gate; this JUN endpoint must not be retuned.

Raw result: `results/v19_hodge_jun_gate_20261010/result.json`.
