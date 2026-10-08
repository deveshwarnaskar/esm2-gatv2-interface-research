# V12 nested optimization smoke — execution amendment — 2026-10-08

**Status: SOFTWARE/DERIVATIVE AMENDMENT BEFORE ANY SMOKE OUTCOME. Frozen data, seed, models, thresholds and endpoints unchanged. Novelty claim: NONE.**

The first execution of the already committed V12 smoke protocol terminated before writing `result.json` and before any standard-vs-V12 metric was exposed. The failure was:

`RuntimeError: element 0 of tensors does not require grad and does not have a grad_fn`

This occurred because the V12 registration-centered branch has an exact architectural null on an example where no receiving residue has at least two incoming interface slots. For such an example, the model output is exactly the frozen-base output and the sample loss is mathematically constant with respect to all V12 adapter parameters.

## Amendment

For each sample term in the same batch objective:

- if the weighted loss term requires gradients, call backward exactly as frozen;
- if it has no trainable dependency, do not call backward on that constant term;
- still include its loss and masked-residue count in the batch/report denominators;
- record the number of structurally zero-gradient samples and masks in the epoch history.

This gives the same gradient as differentiating the complete batch mean because the derivative of the constant term is exactly zero. It does not drop the sample from the reported training loss and does not create a synthetic gradient.

## What did not change

The nested manifest SHA, 154/74 split, seed 7, one-epoch budget, hidden widths, parameter-matching rule, registration-roll control, evaluation metrics and predeclared escalation thresholds are unchanged. No original validation or final-holdout record is introduced.

The failed execution produced no scientific result and therefore supplied no information used to alter a threshold, width, seed or endpoint. The rerun is the first outcome-bearing execution under the corrected derivative handling.
