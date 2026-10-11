# V49 RA-SACT publication-readiness decision

**Date:** 2026-10-11  
**Decision:** **B — INTERESTING BUT NOT YET PUBLICATION-READY**

## Why B, not A

The architecture itself is frozen and the development evidence is strong enough to support a narrow paper concept:

- all ten frozen R1 checks pass;
- the protected original holdout remains sealed;
- JUN shows a significant sequence-aware gain over ACST;
- SH3 shows significant negative transfer from always-on sequence use and exact recovery of the stronger experimental-only baseline under RA-SACT;
- frozen ablations support the intended mechanism without post-hoc tuning;
- the current exact-mechanism literature audit finds no direct match for the full access-regime + source-only reliability/fallback formulation.

However, the safe evidence package still lacks a genuinely independent, non-sensitive confirmation family satisfying the same task geometry under a frozen pre-outcome protocol.

BindingGYM was screened before outcome inspection and failed the prespecified geometry criterion, so it supplies no performance evidence. SH3 is part of the frozen development/protection protocol and therefore cannot be relabeled as independent external validation.

## Why B, not C

The literature audit found close neighbors that eliminate broad novelty claims, but it did **not** identify a publication that clearly subsumes the complete combination of:

- one fixed mutable protein;
- complete/matched sibling interaction-context mutation landscapes;
- a wholly unseen partner/context;
- a tiny target calibration panel;
- completion of the remaining target landscape;
- a source-only sequence/landscape reliability decision;
- conservative admission of sequence-aware transfer;
- exact matched experimental-only fallback;
- strict outer-score isolation.

Therefore the project should not be abandoned as `not novel enough`; it should be framed narrowly and completed with independent evidence.

## Smallest missing scientific evidence

One preregistered, genuinely independent, non-sensitive family/dataset satisfying the same access geometry.

The architecture must remain V49 regardless of the result. A valid confirmation may either:

1. admit the sequence-aware branch and show a matched advantage; or
2. reject the sequence channel prospectively and reproduce the preregistered fallback behavior.

No threshold, grid, fold, calibration rule, or architecture change may be made after seeing the independent target outer score.

## Completed publication package on this branch

- `docs/V49_FINAL_ARCHITECTURE.md`
- `docs/V49_EVIDENCE_TABLE.md`
- `docs/V49_NOVELTY_AUDIT.md`
- `docs/V49_LIMITATIONS.md`
- `docs/V49_REPRODUCTION_GUIDE.md`
- `docs/V49_PAPER_CLAIM_BOUNDARY.md`
- `docs/V49_ARCHITECTURE_DIAGRAM.mmd`
- `docs/V49_RESULTS_TABLE.csv`

## Frozen paper-facing identity

**RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion**

The validated core is non-parametric and does not include ESM-2, GATv2, RFdiffusion, or ProteinMPNN.

## Stop rule

Do not start V50. The next scientific action is evidence closure, not architecture search.