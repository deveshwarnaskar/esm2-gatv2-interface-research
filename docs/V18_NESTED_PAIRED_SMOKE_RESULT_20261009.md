# V18 odd swap-set residual — nested paired smoke result — 2026-10-09

**Status: REJECT_V18_UNDER_FROZEN_RULE. Novelty claim: NONE. Original validation/final holdout and V8 confirmation remain SEALED.**

The frozen V18 paired mechanism smoke completed on the predeclared train-derived 234/58 manifest. No protocol parameter, seed, width, mask pattern, objective, registration transform, or decision threshold was changed after outcome observation.

## Frozen decision metrics

- linear-control actual family-macro NLL: `2.889571476955803`
- V18 actual family-macro NLL: `2.8895713934282057`
- V18 minus linear-control actual NLL: `-8.352759728325054e-08`
- linear-control registration utility: `3.096197738128454e-06`
- V18 registration utility: `3.2300040835425963e-06`
- V18 minus linear-control registration utility: `1.338063454141423e-07`
- required registration-utility gain: `>= 0.0005`

Decision conditions:

1. NLL gap `<= +0.02`: **PASS**.
2. V18 registration utility `> 0`: **PASS** numerically, but only at ~`3.23e-06`.
3. V18 utility gain over the exact-capacity linear control `>= +0.0005`: **FAIL**.

Therefore the predeclared decision is **DO_NOT_ESCALATE_UNDER_FROZEN_RULE**.

The observed utility gain is about 3,700-fold smaller than the frozen engineering threshold. The nonlinear pre-pooling set encoder therefore makes no practically detectable difference from the linearly collapsed control in this one-epoch mechanism screen.

## Additional readouts

Frozen ESM family-macro NLL was `2.8895528794956857`. Both trainable arms are essentially unchanged/slightly worse than that reference. V18 final gates were base `-0.008213826455175877` and swap `0.004706753883510828`. The linear control final gates were base `-0.008213194087147713` and swap `0.004469936713576317`. No structurally zero-gradient samples or masks occurred in either arm.

The actual-versus-rolled family bootstrap summaries for both trained arms remain centered near zero at the `1e-05` scale; they do not support a useful registration effect.

## Decision

Reject V18 as the project's leading architecture under this frozen learning recipe. Do not rescue it by changing activation placement, width, seed, epoch count, paired-loss form, margin, coefficient, registration transform, or decision threshold after seeing this result.

During execution, a potentially cleaner attribution control was noticed: apply the same odd activation after linear pooling rather than remove the activation entirely. However, the result files had already been produced before any amendment could be frozen. That idea is therefore **not** used to reinterpret or rerun V18; doing so now would be post-outcome tuning.

## Scientific implication

Together with V12-V17, this result strongly suggests that the project's current family of matched-registration centering/swap/null residual mechanisms is exhausted under the available train-derived reconstruction/paired-registration development setup. The next architecture, if any, should be a mechanism-level pivot rather than another cosmetic registration-centering variant.

No protected validation or final holdout data were scored. All previous negative checkpoints remain preserved.
