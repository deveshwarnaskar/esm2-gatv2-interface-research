# V49 RA-SACT submission snapshot — 2026-10-12

**Status:** `A — PUBLICATION-CANDIDATE` under the narrow formulation/policy claim.

This document is the submission-facing bookkeeping snapshot for frozen V49. It consolidates already-completed evidence without changing the architecture, thresholds, candidate grids, folds, calibration budgets, metrics, target definitions, or protected-holdout policy.

## 1. Freeze and branch provenance

- submission-package branch: `research/v49-submission-package-sol-20261012`
- publication-readiness parent: `eee3da59be32b88231ff816bd2016b7238758f6a`
- canonical frozen V49 result lineage: `research/v49-regime-adaptive-selector-20261010`
- protocol freeze: `341b9186d125e9fcb687cc2635dd97c13ff77fe4`
- frozen-mechanism audit head: `763b054445b0ab2637a3a510a2aeadb9fe2642f3`
- evidence-integration head carrying the final SH3 reference-equivalence record: `15c062b67ed814e5d391546906e6316462195470`

Scientific state at packaging time:

- `architecture_changed = false`
- `posthoc_tuning = false`
- `protected_holdout_opened = false`
- V50/V51 architecture search is not authorized by this snapshot.

## 2. Core quantitative evidence

### JUN/bZIP — sequence-helpful regime

- RA-SACT macro Spearman: `0.6309003079`
- matched ACST macro Spearman: `0.6152611202`
- delta: `+0.0156391877`
- paired bootstrap 95% CI: `[+0.0081278630,+0.0239528341]`
- target wins/losses: `34/18`
- source-only gate eligible: `6/6` folds
- sequence-aware expert selected: `6/6` folds

The frozen mechanism ablation supports the interpretation that most of the JUN gain is associated with the sequence channel: sequence-only Spearman `0.6285874740`; calibration-only `0.6128066686`.

### MYO3 SH3 — sequence-harmful regime

- RA-SACT macro Spearman: `0.7661099865`
- matched experimental-only SIMPLE_SELECTOR: `0.7661099865`
- exact fallback equality: true
- source-only gate ineligible: `4/4` folds
- historical always-on SACT: `0.7587466262`
- always-on SACT delta vs fallback: `-0.0073633603`
- paired bootstrap 95% CI: `[-0.0116776316,-0.0031207827]`
- sequence-only delta vs fallback: `-0.0098220310`
- sequence-only 95% CI: `[-0.0182651189,-0.0011470985]`

The final reference-equivalence audit records byte-equal historical SH3 predictions for all eight targets and explicitly records `architecture_changed=false`, `posthoc_tuning=false`, and `protected_holdout_opened=false`.

### Independent cyclin/SCAPER confirmation — prospective fallback/protection evidence

- target: B3
- complete all-context substitutions: `245`
- source-selected calibration / disjoint evaluation: `12 / 233`
- source-only reliability gate: `rho=0.0737910139`, one-sided `p=0.2881423715`, ineligible
- RA-SACT = ACST Spearman: `0.8579108844`
- rejected SACT expert Spearman: `0.7843338153`
- conservative residue-position block 95% CI for RA-SACT: `[0.7009344892,0.9147948672]`
- one-shot workflow: `38139315394`
- artifact id: `11702445460`
- artifact digest: `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d`

This is a prospective independent confirmation of conservative fallback/protection. It is not a second positive sequence-gain example and is not an exact full-protein replication.

### KRAS six-partner retrospective stress test

The earlier pristine-qualification attempt correctly aborted under its frozen `>=3000` rule at `2797` and was not relaxed. A separate, explicitly retrospective analysis later applied frozen V49 to the previously established V28 high-confidence KRAS cohort. Because KRAS was already present in project history, this is supportive stress-test evidence rather than pristine validation.

- common high-confidence mutation identities: `352`
- calibration / evaluation per held-out partner: `19 / 333`
- six leave-one-partner-out folds
- RA-SACT macro Spearman: `0.7301910344`
- ACST macro Spearman: `0.7301910344`
- exact fallback: `6/6` folds
- source-only gate eligible: `0/6`
- sequence-aware expert selected: `0/6`
- always-on SACT macro Spearman: `0.7319669789`
- always-on SACT − ACST: `+0.0017759445`
- paired 95% CI: `[-0.0114790499,+0.0134739205]`
- workflow: `38141108831`
- artifact id: `11702737754`
- artifact ZIP SHA-256: `722a1ad2dc20b22414c05addf3f91dadb8608827927a974fc6578f68d6582d41`

KRAS therefore strengthens the cross-family conservative-routing story but does not add a statistically reliable sequence-transfer gain.

## 3. Frozen mechanism-ablation provenance

Successful workflow: `38112886403`

- head: `763b054445b0ab2637a3a510a2aeadb9fe2642f3`
- artifact: `v49-frozen-mechanism-ablation`
- artifact id: `11691724459`
- artifact ZIP SHA-256: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`
- all ten frozen reproduction/sealing checks: PASS
- protected holdout sealed: true
- post-hoc tuning: false

The earlier failed SH3 reproduction check was traced to an audit-helper transcription error in the historical V37 calibration-weight operator. Repair commit `a7025a5b0401677056015c3577dbb3599403ef8e` restored the historical operator for verification. No V49 scientific choice or prediction changed.

## 4. Evidence hierarchy

1. **JUN/bZIP:** positive sequence-aware development regime with statistically supported matched gain.
2. **MYO3 SH3:** internal negative-transfer regime with exact protected fallback and significantly worse always-on sequence transfer.
3. **Cyclin/SCAPER:** prospectively frozen independent motif-level fallback/protection confirmation.
4. **KRAS:** retrospective six-partner fallback/protection stress test.
5. **BindingGYM / ATGL / stricter exact-construct cyclin attempts:** clean qualification failures retained as integrity evidence; criteria were not weakened after access.

## 5. Claim boundary

Defensible submission framing:

> We study low-shot sibling-context mutation-landscape completion, in which complete or matched-complete response landscapes are available for related contexts while a previously unseen context provides only a small calibration panel. RA-SACT uses source/training information to decide whether sequence-aware transfer is reliable; when it is not, the policy returns the matched experimental-only calibrated-transfer predictor exactly.

Do **not** claim invention of:

- few-shot protein-fitness prediction;
- DMS transfer or multi-source learning;
- collaborative filtering / matrix completion;
- sequence-similarity weighting;
- target-aware source selection;
- generic gating or mixture-of-experts;
- generic negative-transfer avoidance;
- ESM-2, GATv2, RFdiffusion, or ProteinMPNN components in the validated V49 core;
- universal superiority or worldwide proof of novelty.

## 6. Literature refresh on 2026-10-12

A bounded fresh search was performed after the 2026-10-11 internal novelty audits. Newly checked neighboring 2026 work included:

- **TransE-MDTI** (2026): few-shot transfer for mutation-sensitive drug-target interaction prediction using ESM2-derived mutation-aware representations. This reinforces that generic mutation-aware few-shot transfer is prior art; it does not instantiate the fixed-mutable-protein, complete-sibling-landscapes, tiny unseen-partner calibration, source-only reliability switch, and exact experimental-only fallback regime.
- **Cerebra-Epistasis** (bioRxiv, 2026-09-24): structure-aware, epistasis-aware mutation-atlas prediction, including low-N held-out mutant-combination evaluation. This is a neighboring landscape-completion direction but addresses mutation-order/epistasis extrapolation rather than unseen interaction-context completion with sibling partner landscapes.
- **A large-scale 2026 ESM-2 DMS benchmark** across 217 assays: reinforces that zero-shot sequence-model fitness prediction is established and should not be described as RA-SACT novelty.
- **HydrAffinity / preparation-free protein-ligand MoE work** (2026): reinforces that adaptive expert routing in molecular prediction is established and not a novelty claim for RA-SACT.

No exact formulation collision was identified in this bounded refresh, but that is not proof of worldwide novelty. A conventional human/domain-expert systematic review remains a pre-submission requirement.

## 7. Submission decision

`A — PUBLICATION-CANDIDATE` remains appropriate under the narrow claim boundary.

The architecture/science phase is frozen. Remaining work is packaging rather than model search: final figures/tables, venue bibliography style, human/domain-expert literature review, and an immutable release/tag after the submission snapshot is finalized.
