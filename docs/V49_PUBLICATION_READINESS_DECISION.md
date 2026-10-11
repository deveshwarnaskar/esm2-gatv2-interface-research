# V49 RA-SACT publication-readiness decision

**Date:** 2026-10-11  
**Decision:** **A — PUBLICATION-CANDIDATE**

The V49 package is a publication candidate under a narrow formulation/policy claim. This decision does not assert worldwide novelty or guaranteed acceptance.

## Evidence supporting A

- all ten frozen V49 R1 checks pass;
- protected original holdout remains sealed;
- JUN: sequence-aware RA-SACT `0.6309003079` vs ACST `0.6152611202`, paired 95% CI excludes zero, wins `34/52`;
- SH3: source-only gate ineligible `4/4`; RA-SACT returns the stronger experimental-only baseline exactly; always-on SACT is significantly worse;
- frozen mechanism ablations support the intended sequence-helpful/sequence-harmful interpretation without post-hoc tuning;
- exact-mechanism literature audit found no direct collision for the complete narrow access-regime + source-only reliability/fallback formulation, while rejecting broad novelty claims;
- independent non-sensitive cyclin/SCAPER test was frozen before outcome access and completed successfully.

## Independent confirmation

Cyclin/SCAPER, frozen B3 target:

- complete all-context substitutions: `245` (`180` required);
- calibration/evaluation: `12 / 233`;
- source-only gate: `rho=0.0737910139`, one-sided `p=0.2881423715`, ineligible;
- selected path: ACST `FULL_RIDGE(lambda=100)`;
- RA-SACT/ACST Spearman: `0.8579108844`;
- conservative position-block 95% CI: `[0.7009344892,0.9147948672]`;
- available SACT expert: `0.7843338153`;
- RA-SACT equals ACST exactly; matched delta `0.0`;
- post-hoc tuning: false;
- architecture changed: false;
- protected holdout opened: false.

This independently confirms the fallback/protection half of RA-SACT. It does not provide a second positive sequence-aware gain.

## Claim boundary

The paper may argue for a **potentially distinctive low-shot sibling-context landscape-completion access regime with a conservative source-only reliability policy and exact experimental-only fallback**.

It must not claim invention of few-shot fitness prediction, DMS transfer, collaborative filtering, sequence similarity, generic gating/MoE, target-aware source selection, or negative-transfer avoidance.

## Main remaining weakness

The independent confirmation is orthogonal motif-level evidence: its mutable object is a 13-residue docking peptide, and the preregistered partner representation used canonical full-length cyclin sequences rather than the assay's truncated constructs.

The highest-value follow-up is a second independent full-protein family with matched partner representations, ideally with source-only eligibility and a positive sequence-aware matched gain. That is a generality-strengthening follow-up, not a blocker to calling the current package a publication candidate.

## Negative evidence retained

- BindingGYM: geometry qualification failure before outcomes.
- KRAS: frozen `>=3000` rule failed at `2797`; no outer score; threshold not relaxed; prior KRAS project history later discovered.
- Cyclin/SCAPER: successful independent confirmation.

## Submission-facing identity

**RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion**

Validated core is non-parametric and excludes ESM-2, GATv2, RFdiffusion, and ProteinMPNN.

## Stop rule

Do not start V50 from these results. V49 remains frozen. Remaining work is manuscript/figure/reference-implementation packaging and external human literature review, not architecture search.
