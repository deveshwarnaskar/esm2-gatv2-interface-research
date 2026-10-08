# V14 paired-registration training follow-up — result — 2026-10-08

**Status: `TERMINATE_V14_AS_LEADING_CANDIDATE`. Novelty claim: NONE. Original reconstruction-only V14 result remains negative. Original validation/final holdout remain SEALED.**

This executes the separately frozen paired actual-versus-registration-null training recipe without changing the V14 architecture, data split, seed, masks, widths, registration transform, evaluation thresholds or one-epoch budget.

## Result

- V14 minus standard actual family-macro NLL: **+0.0008619521** (first condition `<= +0.02` passes).
- standard registration utility: **+0.0000247177**.
- V14 registration utility: **+0.0000000843**.
- V14 minus standard registration utility: **-0.0000246333**.
- required registration-utility gain: **>= +0.005**.

The paired objective therefore does not rescue the defining V14 mechanism. The ordinary adapter again retains a small positive registration signal while V14's heavily purified logit branch remains essentially insensitive on the family-separated smoke development split.

## Decision

Terminate V14 as the project's leading architecture. Do not tune its coefficient, margin, widths, masks, seed, epoch count, transform or thresholds after this result. The implementation and both negative smoke outcomes remain durable negative evidence.

The exact-collision update also narrows historical originality: geometry-conditioned amino-acid coupling is already directly occupied by Holland & Grigoryan (Protein Science 2022, DOI `10.1002/pro.4280`). Even if an identical three-axis purification implementation has not been found, the broad mechanistic interpretation is not new.

No protected validation/final-holdout data were scored. PR #5/#6 and all earlier negative checkpoints remain untouched.
