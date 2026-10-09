# V18 odd swap-set residual — paired mechanism smoke result — 2026-10-09

**Status: `DO_NOT_ESCALATE_UNDER_FROZEN_RULE`. Novelty claim: NONE. Original validation/final holdout and V8 confirmation remain SEALED.**

The frozen V18 screen compared the odd nonlinear swap-set residual with its parameter-identical `linear_control`. Both arms used exactly 108,610 trainable parameters, identical initialization, frozen ESM-2 8M, the same 234/58 train-derived split, the same masks, one CPU epoch, and the same paired actual-vs-registration-roll objective.

## Frozen decision metrics

- V18 minus linear-control actual family-macro NLL: `-8.352759728325054e-08` (passes the `<= +0.02` non-degradation condition).
- linear-control registration utility: `+3.096197738128454e-06`.
- V18 registration utility: `+3.2300040835425963e-06`.
- V18 minus linear-control registration utility: `+1.338063454141423e-07`.
- required registration-utility gain: `>= +0.005`.

V18 therefore fails the defining advancement criterion by roughly five orders of magnitude. The nonlinear branch is numerically almost indistinguishable from the linear collapsed control on the frozen mechanism endpoint.

The V18 actual family-macro NLL is `2.8895713934282057`; the linear control is `2.889571476955803`. V18's family-bootstrap actual-versus-roll interval spans zero (`[-1.2960219058860726e-05, +6.302035584741709e-06]`). Its final gates moved (`base_gate=-0.008213826455175877`, `swap_gate=+0.004706753883510828`), so nonzero gates do not substitute for mechanism utility.

## Decision

Do not tune V18 after this outcome. Do not change the width, odd nonlinearity, seed, epoch count, learning rate, paired objective, masks, registration transform, or thresholds to rescue it. Preserve the implementation because its algebraic distinction from V17 is real, but reject immediate escalation under this learning recipe.

The result does not prove that every nonlinear set encoder over swap contrasts is useless. It establishes that this predeclared V18 implementation did not produce meaningful registration utility beyond its exact-capacity linear control on the train-derived smoke split.

No protected validation or final-holdout record was scored.
