# V49 RA-SACT publication-readiness decision

**Original decision date:** 2026-10-11  
**Packaging reconciliation:** 2026-10-12  
**Decision:** **A — PUBLICATION-CANDIDATE**

The V49 package is a publication candidate under a narrow formulation/policy claim. This decision does not assert worldwide novelty, universal superiority, full-protein generality, or guaranteed acceptance.

## Evidence supporting A

- all ten frozen V49 R1 integrity conditions pass;
- protected original holdout remains sealed;
- JUN: sequence-aware RA-SACT `0.6309003079` vs ACST `0.6152611202`, delta `+0.0156391877`, paired 95% CI `[+0.0081278630,+0.0239528341]`, wins `34/52`;
- SH3: source-only gate ineligible `4/4`; RA-SACT returns the stronger experimental-only baseline exactly; historical always-on SACT is significantly worse (`-0.0073633603`, 95% CI `[-0.0116776316,-0.0031207827]`);
- frozen mechanism ablations support the sequence-helpful/sequence-harmful interpretation without post-hoc tuning;
- final SH3 reference-equivalence audit records byte-equal historical predictions for all eight targets without architecture change;
- exact-mechanism literature audits and the 2026-10-12 bounded refresh found no direct collision for the complete narrow access-regime + source-only reliability/fallback formulation while rejecting broad novelty claims;
- independent non-sensitive cyclin/SCAPER test was frozen before outcome access and completed successfully;
- a separate retrospective six-partner KRAS stress test exercises the conservative fallback path in a third interaction family without changing V49.

## Frozen ablation provenance

- successful workflow: `38112886403`
- head: `763b054445b0ab2637a3a510a2aeadb9fe2642f3`
- artifact id: `11691724459`
- artifact SHA-256: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`
- all ten reproduction/sealing checks: PASS
- `posthoc_tuning=false`
- `protected_holdout_opened=false`

The verification repair at `a7025a5b0401677056015c3577dbb3599403ef8e` corrected an audit-helper transcription of the historical V37 operator only; it did not alter V49 scientific choices or predictions.

## Independent confirmation

Cyclin/SCAPER, frozen B3 target:

- complete all-context substitutions: `245`;
- calibration/evaluation: `12 / 233`;
- source-only gate: `rho=0.0737910139`, one-sided `p=0.2881423715`, ineligible;
- selected path: ACST `FULL_RIDGE(lambda=100)`;
- RA-SACT/ACST Spearman: `0.8579108844`;
- conservative position-block 95% CI: `[0.7009344892,0.9147948672]`;
- available SACT expert: `0.7843338153`;
- RA-SACT equals ACST exactly;
- post-hoc tuning: false;
- architecture changed: false;
- protected holdout opened: false;
- workflow `38139315394`; artifact `11702445460`.

This prospectively confirms the fallback/protection half of RA-SACT. It does not provide a second positive sequence-aware gain.

## Retrospective KRAS stress test

The pristine KRAS qualification attempt correctly aborted under its frozen `>=3000` rule at `2797`; that threshold was not relaxed. A later, separately labeled retrospective analysis applied frozen V49 to the previously established V28 high-confidence cohort:

- six partner contexts;
- `352` common high-confidence mutation identities;
- `19 / 333` calibration/evaluation per held-out partner;
- gate eligible `0/6`;
- RA-SACT = ACST macro Spearman `0.7301910344`;
- always-on SACT `0.7319669789`;
- always-SACT delta `+0.0017759445`, 95% CI `[-0.0114790499,+0.0134739205]`;
- exact fallback `6/6`;
- workflow `38141108831`; artifact `11702737754`.

KRAS is supportive cross-family protection evidence but is not pristine independent validation and does not add a positive sequence-transfer result.

## Claim boundary

The paper may argue for a **potentially distinctive low-shot sibling-context landscape-completion access regime with a conservative source-only reliability policy and exact experimental-only fallback**.

It must not claim invention of few-shot fitness prediction, DMS transfer, collaborative filtering, sequence similarity, generic gating/MoE, target-aware source selection, negative-transfer avoidance, or mutation-landscape prediction as generic concepts.

## Main remaining scientific limitation

The independent confirmation is orthogonal motif-level evidence: its mutable object is a 13-residue docking motif, and the preregistered partner representation used canonical full-length cyclin sequences rather than the assay's truncated constructs. Positive sequence-aware gain remains concentrated in JUN/bZIP.

A future matched full-protein family with exact partner representations and, ideally, source-supported positive sequence transfer would strengthen generality. It is a follow-up opportunity, not permission to retune frozen V49 and not a blocker to the current publication-candidate label.

## Negative/integrity evidence retained

- BindingGYM: geometry qualification failure before outcomes.
- KRAS pristine qualification: frozen `>=3000` rule failed at `2797`; no threshold relaxation.
- ATGL: qualification failed before target scoring under the frozen author-defined-amino-acid-scalar rule.
- stricter exact-construct cyclin follow-up: terminated before protected target scoring because exact construct sequences were not reproducibly available.
- historical failed/negative checkpoints remain preserved rather than hidden.

## Submission-facing identity

**RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion**

The validated core is non-parametric and excludes ESM-2, GATv2, RFdiffusion, and ProteinMPNN.

## Stop rule

Do not start V50 from these results. V49 remains frozen. Remaining work is submission packaging: rendered figures/tables, venue-specific bibliography and formatting, human/domain-expert literature review, and an immutable final release/tag after the submission snapshot is frozen.
