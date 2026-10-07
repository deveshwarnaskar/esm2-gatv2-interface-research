# V7 Myo3/Myo5 SH3 repeated-partner materialization — 2026-10-08

**Status: ONE-FAMILY MEASUREMENT-MAPPING PASS. Primary target-geometry arm: NOT YET AUTHORIZED. Novelty claim: NONE.**

This is a score-blind source/materialization checkpoint. No CIGAT/target-residual model output was used to choose mutations, partners or backgrounds. PR #5, PR #6, V5/V6 failures, historical validation data and the original final holdout remain untouched.

## Frozen public source

Dibyachintan et al., *Nature Communications* 16, 1530 (2025), DOI `10.1038/s41467-025-56597-0`.

- raw sequencing: SRA BioProject `PRJNA1079703`;
- processed analysis/code: Zenodo `10.5281/zenodo.14421909` and `Landrylab/Dibyachintan_et_al_2024`;
- Supplementary Data 2 SHA256: `535875e32f7beeb294728610b98876317cb39c3d5af0666840b72aa496c18b7b`;
- Supplementary Data 3 SHA256: `125d14ffd5d7f54a2ba60ed0113888d724fa1430365c47414ff5dde48c589149`;
- deterministic V7 audit output SHA256: `8c1301d4e0fa6ffd92935b789177931a2751cead9911198253528157994ceda7`.

The audit was independently rerun from the same pinned inputs and produced the identical output hash.

## Measurement semantics

The source uses a DHFR-PCA growth selection to quantify protein interaction effects. Supplementary Data 3 contains three biological-replicate functional effects (`dF1`, `dF2`, `dF3`), the aggregate `dF`, uncertainty and a binding/non-binding classification.

The paper scales the functional effect so silent-like variants are near 1 and premature-stop-like variants are near 0. V7 therefore preserves this as a **growth-derived functional interaction score**. It is not renamed Kd, affinity, or binding ΔΔG.

Processed table counts are:

- `37,188` rows;
- `35,455` non-synonymous rows;
- `1,733` synonymous rows;
- `24,710` rows labeled binding and `12,478` labeled non-binding by the source.

## Physical binder reconstruction

The complete 59-residue WT SH3 sequences reconstructed from the pinned table are:

- Myo3: `PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK`
- Myo5: `PMFEAAYDFPGSGSPSELPLKKGDVIYITREEPSGWSLGKLLDGSKEGWVPTAYMKPHS`

Both domains have exactly positions 1–59 represented. Myo3 and Myo5 are homologous paralogs; they remain one transitive SH3-family component rather than being counted as independent confirmation families.

## Exact repeated-partner coverage

The same eight interaction partners are assayed in four domain/locus backgrounds:

`Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2`.

All four backgrounds contain all 59 mutation positions and very dense repeated-partner coverage:

- **MYO3 locus / Myo3 domain:** `1,121` unique non-WT substitutions; `1,120` are measured in all eight partners.
- **MYO3 locus / Myo5 domain:** `1,116` unique substitutions; `1,115` in at least two partners and `1,109` in all eight.
- **MYO5 locus / Myo3 domain:** `1,095` unique substitutions; `1,094` in at least two partners and `1,078` in all eight.
- **MYO5 locus / Myo5 domain:** `1,113` unique substitutions; all `1,113` in at least two partners and `1,103` in all eight.

For reference, a fully complete 59-position × 19 non-WT-AA single-substitution library contains `1,121` substitutions. There were zero conflicting duplicate mutation/partner rows in the deterministic V7 reconstruction.

This is strong data geometry for asking whether the **same amino-acid substitution changes utility across partner contexts**. It still contributes only **one SH3 family component** to outer family-generalization.

## What is already prior art here

The paper itself demonstrates that the same mutation can have partner-specific and paralog-background-specific effects. Therefore neither of these can be claimed as new:

- predicting that mutation effects depend on interaction partner;
- separating a generic mutation effect from a partner-specific effect conceptually.

Any defensible project contribution must remain narrower: a fixed-backbone sequence-design distribution with a target-dependent structural residual, trained/evaluated on measured repeated-partner effects and then shown to generalize across independently held-out binder/target families beyond strong predictors and established inverse folders.

## Structure gate

The source cites PDB `1RUW` for the Myo3 SH3 structure used to map functional scores. That is useful binder-fold provenance, but V7 has **not yet pinned equivalent complex structures for the eight assay partners**.

Consequently this source passes the repeated-partner **measurement** gate but does not yet authorize the primary target-geometry residual arm. Before geometry use, V7 needs a prospective complex-structure source/mapping protocol that is independent of assay outcomes and applies the same plausibility rules across partner contexts.

If that structure gate cannot be satisfied, SH3 remains a high-value sequence/assay comparator and scalar-target baseline source, but it is excluded from the primary geometry-conditioned experiment. Thresholds will not be weakened after performance is observed.

## Decision

`PASS_FOR_ONE_FAMILY_REPEATED_PARTNER_MEASUREMENT_MAPPING; GEOMETRY_BRANCH_PENDING`.

Durable artifacts:

- `results/v7_sh3_repeated_partner_audit_20261008/aggregate.json`
- `scripts/external_data/audit_sh3_repeated_partner_v7.py`
