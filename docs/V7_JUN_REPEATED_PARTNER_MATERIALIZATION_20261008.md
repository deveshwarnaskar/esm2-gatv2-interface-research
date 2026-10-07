# V7 JUN/bZIP repeated-partner materialization — 2026-10-08

**Status: ONE-FAMILY MEASUREMENT-MAPPING PASS. Primary target-structure residual training: NOT YET AUTHORIZED. Novelty claim: NONE.**

This checkpoint materializes the public JUN/bZIP repeated-partner source prospectively, before any new CIGAT/target-residual model is fit or scored. It does not alter PR #5, PR #6, the V5/V6 negative gates, historical validation data or the original final holdout.

## Frozen source

Source: Bendel et al., *Nature Communications* 15, 8868 (2024), DOI `10.1038/s41467-024-53195-4`.

- analysis code: `gdiss/JUN_specificity@7f8eb6e6a55da5c96be49082e0ac23179db809e3`;
- raw sequencing: GEO `GSE245326`;
- article supplementary workbook SHA256: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`;
- pinned physical bZIP partner-sequence table SHA256: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`;
- deterministic audit output SHA256: `af8b2b11954303a57b678d4f90fca0d8856a4405d9bb8d25b175c83fd29d766e`.

The audit was executed twice from the same pinned bytes and produced the same output hash.

## Important sequence-mapping correction

The supplementary workbook's `aa_seq` field contains the physical JUN bZIP sequence followed by a synthetic target-code segment. Likewise, `bZ_aa_seq` is a target encoding used by the source analysis; it is **not the physical partner amino-acid sequence**.

For V7, the target protein sequence therefore comes from the source repository's pinned `TableS1_wt_partners_barcodes.txt`, while the first 62 amino acids of `aa_seq` are used to reconstruct the assayed JUN sequence. This prevents the synthetic target code from being accidentally supplied to a protein sequence model as if it were a biological sequence.

The canonical assayed JUN sequence recovered from that table is:

`QERIKAERKRMRNRIAASKCRKRKLERIARLEEKVKTLKAQNSELASTANMLREQVAQLKQK`

The source library IDs use heptad-like site labels such as `1a`, `1b`, ..., `5d`; their numeric prefix is not the canonical JUN sequence position. The score-blind audit reconstructs each site from the actual one-amino-acid sequence difference and verifies a consistent map for all 32 designed sites. The mapped physical JUN positions are 28 through 59.

## Exact repeated-partner coverage after source QC

The published source QC flag is respected directly. Among the `30,180` workbook rows, `26,648` have `filt == FALSE` and no stop codon, matching the source's reported post-QC scale.

The deterministic reconstruction finds:

- `52` quantified bZIP partner contexts;
- exactly one WT JUN row in every quantified partner context;
- `579` unique exact JUN single-amino-acid substitutions;
- `32` designed JUN positions;
- all 20 canonical mutant amino-acid identities represented somewhere in the library;
- `573/579` exact substitutions measured in at least two partner contexts;
- `294/579` exact substitutions measured in **all 52** quantified partner contexts;
- zero malformed JUN-prefix rows, zero non-single-JUN QC rows and zero duplicate mutation/partner rows.

This is unusually strong repeated-context data geometry for the target-differential endpoint. It is still **one bZIP family component**, not 52 independent families.

## Structure-provenance subset frozen without looking at assay effects

The source paper deposited five AlphaFold2-multimer JUN/partner complex models in ModelArchive. V7 freezes **all five** as the structure-provenance subset, rather than choosing favorable partners from the measured effects:

- JUN/FOS: `ma-umsl9`;
- JUN/JUN: `ma-pvzu3`;
- JUN/BATF2: `ma-dv38s`;
- JUN/MAF: `ma-stsaw`;
- JUN/DDIT3: `ma-fruyw`.

Within these five preselected structural contexts:

- `564` exact substitutions are measured in at least two of the five contexts;
- `484` exact substitutions are measured in **all five** contexts;
- pairwise shared substitution counts range from `486` to `558`.

The paper states that these complexes were generated with AlphaFold2-multimer 2.3.2 and selected by lowest inter-subunit average PAE. They are predicted complexes, not experimentally solved interfaces, and must stay labeled as such.

## Label semantics and prior-art consequence

The source already fits a thermodynamic model that separates mutation effects shared across interaction partners from partner-specific specificity effects. Therefore **global-versus-partner-specific mutation decomposition is prior art and cannot be claimed as this project's novelty**.

For a future V7 measured objective, direct within-partner normalized assay values must remain distinguishable from source-model-derived quantities (`ddG_mut`, `glob`, `spe`). The latter are useful diagnostics/controls but must not be silently renamed as independent direct binding measurements.

This source is especially valuable because it makes the same-substitution/multiple-partner comparison observable while simultaneously making the novelty bar harder: our contribution, if any, must come from the full fixed-backbone generative structural-residual mechanism and family-held-out evidence, not from the decomposition itself.

## Decision

`PASS_FOR_ONE_FAMILY_REPEATED_PARTNER_MEASUREMENT_MAPPING`.

This does **not** yet authorize the primary target-geometry branch. Before JUN contributes to the structure-conditioned experiment, V7 still requires:

1. pinned coordinate bytes and license/provenance for the five ModelArchive complexes;
2. deterministic chain/sequence mapping to the assayed 62-aa JUN segment;
3. one fixed canonical JUN backbone across target contexts or a prospectively frozen harmonization procedure;
4. interface/contact and severe-clash QC performed without assay outcomes;
5. inclusion in the transitive binder-family **or target-family** outer-component graph.

If those checks fail, JUN remains a sequence/assay repeated-partner comparator but is excluded from the primary geometry-residual arm. Thresholds are not relaxed after results are seen.

## Durable artifact

Machine-readable audit: `results/v7_jun_repeated_partner_audit_20261008/aggregate.json`.

Executable audit: `scripts/external_data/audit_jun_repeated_partner_v7.py`.
