# V49 RA-SACT cyclin/SCAPER independent confirmation — 2026-10-11

**Final status: `CYCLIN_SCAPER_V49_INDEPENDENT_CONFIRMATION_COMPLETE`.**

This is the first integrity-valid, non-sensitive, prospectively frozen independent confirmation on the safe V49 publication branch. It is an **orthogonal motif-level confirmation**: the mutable object is a 13-residue docking peptide rather than a full folded protein, so it should not be described as an identical-domain replication.

## Protocol integrity

Preregistration: `docs/V49_CYCLIN_SCAPER_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md`, committed at `8a29a2a2ae8802985e7499faa6e92acf0f8a43e0` before Supplementary Data 4 was opened.

The successful one-shot confirmation ran in GitHub Actions:

- run: `38139315394`
- job: `114469698405`
- head: `0424b48f2131f33f4b28f4c02323b210249ff082`
- conclusion: `success`
- artifact: `v49-cyclin-scaper-independent-confirmation`
- artifact ID: `11702445460`
- artifact digest: `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d`

The workflow mechanically verified both the frozen V49 head and preregistration ancestry before scoring.

No architecture, threshold, candidate grid, target, calibration budget, gate, metric, bootstrap definition or protected holdout was changed after outer-score access.

## Frozen data qualification

The preregistered SCAPER background and B3 target passed all qualification rules.

- required all-context complete substitutions: at least `180`
- observed complete all-11 substitutions: `245`
- target calibration variants: `12`
- target evaluation variants: `233`
- evaluation residue positions: `13`
- unique mutable parent backgrounds: `1`
- parent length: `13`

The exact Supplementary Data 4 workbook was provenance-pinned:

- PMCID: `PMC12356897`
- workbook: `41467_2025_62765_MOESM6_ESM.xlsx`
- SHA-256: `ba82948a298f2980cac41cc1c051dc9113938e2383a2d768dbcf810bf450a6da`
- bytes: `10076782`

## Source-only reliability decision

Using the ten frozen source cyclin contexts only:

- sequence/landscape distance correlation: `rho = 0.07379101394936206`
- one-sided Mantel p-value: `0.2881423715256949`
- permutations: `5,000`
- gate eligible: **false**

Therefore RA-SACT was required to return the experimental-only ACST path exactly.

Source-only inner selection was also consistent with the conservative decision:

- best ACST inner macro Spearman: `0.7856250687795752`
- best SACT inner macro Spearman: `0.7848936335727811`
- selected ACST candidate: `FULL_RIDGE(lambda=100)`
- best SACT candidate: `tau=10`, `beta=4`

## Independent outer result

On the disjoint B3 evaluation set:

| Arm | Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| RA-SACT | `0.8579108844` | `0.3599674685` | `0.30` |
| ACST | `0.8579108844` | `0.3599674685` | `0.30` |
| SACT | `0.7843338153` | `0.4540536806` | `0.20` |

RA-SACT equals ACST **prediction-for-prediction** because the source-only gate rejected sequence transfer.

`RA-SACT - ACST Spearman = 0.0` exactly.

The independent sequence-aware SACT arm would have been substantially worse on this target, making this a direct prospectively controlled example of the negative-transfer behavior RA-SACT is intended to avoid.

## Uncertainty

20,000 frozen bootstrap replicates, seed `20261011`:

- mutation-level RA-SACT Spearman 95% CI: `[0.8106223359, 0.8921165536]`
- residue-position block RA-SACT Spearman 95% CI: `[0.7009344892, 0.9147948672]`

The position-block interval is the conservative manuscript interval because it respects dependence among substitutions at the same short-peptide position.

Both mutation-level and position-block intervals for `RA-SACT - ACST` are exactly `[0,0]` because the predictions are identical by policy.

## Interpretation

This result independently confirms the **fallback/protection half** of RA-SACT under a frozen pre-outcome protocol:

1. an unrelated human multi-partner system passed the task-geometry qualification;
2. the sequence cue was not supported by source-only evidence;
3. RA-SACT rejected the sequence-aware path before target outer scoring;
4. the exact experimental-only path achieved strong target ranking;
5. the always-available SACT expert was materially worse;
6. no post-score retuning occurred.

It does **not** provide a second independent example where the sequence-aware branch is positively selected. The positive-branch evidence remains JUN/bZIP. Therefore the manuscript should claim cross-regime reliability and negative-transfer avoidance, not universal sequence benefit.

## Important limitation

The independent mutable object is a short docking motif, and the preregistered partner representation used reviewed full-length canonical human UniProt cyclin sequences rather than the assay's truncated construct sequences. This representation was frozen outcome-blind and must not be changed after the result. It makes the confirmation valuable as an orthogonal policy test, but weaker than a second full-protein family with matched experimental partner constructs.

## Protected holdout

The original protected PINDER holdout remained sealed throughout this confirmation.
