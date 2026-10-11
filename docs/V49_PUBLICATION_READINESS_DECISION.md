# V49 RA-SACT publication-readiness decision

**Date:** 2026-10-11  
**Decision:** **A — PUBLICATION-CANDIDATE**

## Why A now

The package has crossed the evidence threshold that previously kept it at B:

- all ten frozen V49 R1 checks pass;
- the protected original holdout remains sealed;
- JUN shows a significant sequence-aware gain over ACST;
- SH3 shows significant negative transfer from always-on sequence use and exact recovery of the stronger experimental-only baseline under RA-SACT;
- frozen ablations support the intended mechanism without post-hoc tuning;
- the exact-mechanism literature audit finds no direct match for the complete narrow access-regime + source-only reliability/fallback formulation;
- a genuinely independent, non-sensitive cyclin/SCAPER confirmation was prospectively frozen before outer-score access and completed successfully with no post-score retuning.

The independent test did not manufacture a sequence benefit. Instead, it prospectively exercised the policy's conservative branch:

- qualification passed with `245` complete all-context substitutions;
- `12` source-only calibration mutations and `233` disjoint evaluation mutations were used;
- the source-only gate was ineligible (`rho=0.0737910139`, one-sided `p=0.2881423715`);
- RA-SACT selected ACST `FULL_RIDGE(lambda=100)` exactly;
- independent B3 Spearman was `0.8579108844`;
- conservative residue-position block 95% CI was `[0.7009344892,0.9147948672]`;
- the available SACT expert scored only `0.7843338153`;
- RA-SACT and ACST predictions were exactly equal, with matched delta `0.0` by design.

That is direct, preregistered, non-sensitive evidence that the source-only reliability policy can reject an unsupported sequence channel before outer scoring and preserve the stronger experimental-only path.

## Why A does not mean “proven globally novel”

The literature audit found close neighbors that eliminate broad novelty claims. The paper must not claim invention of:

- few-shot protein fitness prediction;
- DMS transfer;
- collaborative filtering;
- sequence-similarity source weighting;
- mixture-of-experts/gating;
- target-aware source selection;
- generic negative-transfer avoidance;
- a new transformer/GNN/diffusion operator.

The potentially publishable contribution remains the **complete access regime + conservative source-only reliability policy + controlled cross-regime evidence**.

## Why the independent evidence is sufficient for “publication-candidate” but still limited

The cyclin/SCAPER experiment is orthogonal motif-level confirmation rather than an identical full-protein replication. Its mutable object is a 13-residue docking peptide, and the preregistered partner representation used reviewed canonical full-length cyclin sequences rather than the assay's truncated constructs.

Therefore the evidence is strong enough to call the work a **publication candidate**, but the manuscript must explicitly state that:

- positive sequence-aware transfer is still demonstrated most strongly in JUN;
- the independent cyclin experiment confirms fallback/protection rather than a second positive sequence-aware gain;
- a future independent full-protein family with matched partner representations would strengthen generality substantially.

Those are limitations, not a justification for restarting architecture search.

## Failed/aborted evidence attempts retained

- BindingGYM: outcome-blind geometry qualification failure before scoring.
- KRAS: preregistered `>=3000` shared-mutation rule failed at `2797`; no outer score; threshold not relaxed; prior KRAS project history later discovered.
- Cyclin/SCAPER: successful independent confirmation.

Negative qualification attempts remain part of the research record and must not be deleted.

## Current submission-facing identity

**RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion**

The validated core is non-parametric and does not include ESM-2, GATv2, RFdiffusion, or ProteinMPNN.

## What remains before manuscript submission

These are packaging/review tasks rather than missing architecture evidence:

1. turn the committed results into manuscript figures/tables without re-analysis-driven tuning;
2. conduct a human/domain-expert systematic literature check of the narrow novelty wording;
3. clean the reference implementation into one standalone module while regression-testing exact outputs;
4. write the manuscript with the narrow claim boundary and explicit independent-confirmation limitations;
5. preserve the original protected PINDER holdout and all negative checkpoints.

## Stop rule

Do not start V50 from these results. V49 remains frozen. The highest-value scientific follow-up is a second independent full-protein family, not architecture redesign.
