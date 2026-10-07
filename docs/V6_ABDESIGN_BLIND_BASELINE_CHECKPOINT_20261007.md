# V6 AbDesign blind baseline checkpoint — 2026-10-07

**Status: frozen before ProteinMPNN outcome comparison. Novelty claim: NONE.** This checkpoint operationalizes the already committed `V6_SINGLE_TARGET_FALLBACK_FREEZE_20261007.md` after the paired V6 gate failed. It does not reopen V5, train IQDI/APUIF/CIGAT, use PR #5/#6 for selection, or inspect the original validation/final holdout.

## Outcome-stripped cohort

The pinned AbDesign archive and mutation table are unchanged:

- `abdesign.tar.gz` SHA256 `988ef0c28b92efe5c36fa620cb4aa48164bf3d1c78c5752e4159709dba468e32`
- `datasets_mut.csv` SHA256 `a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e`
- source license: CC BY-NC 4.0; raw source data are not redistributed in the repository.

`prepare_v6_abdesign_blind_manifest.py` verifies those hashes, the frozen 14-PDB panel, ELISA endpoint schema, H-chain mutation schema and exact source row IDs. It reads only the standardized wild-type refined A/H/L complex from the archive for each PDB. Every selected residue must have complete N/CA/C/O and exact wild-type identity. It also reconstructs the single-mutant heavy sequence from the wild-type PDB and requires exact equality to the source row's mutant heavy sequence, while the light and antigen sequences must match the wild-type PDB exactly.

Result: **658/658 rows mapped, 14/14 complexes, 54 unique H-chain sites, 13 exact antigen-sequence clusters, zero mapping/completeness failures.** The committed blind manifest contains mutation identity and structure/source hashes but no ELISA value.

Blind manifest SHA256: `da33fa7ccce03b4557d5f6871aba2376f8849575b518b2d849886e7096a7529b`.

## Frozen official ProteinMPNN scoring implementation

The blind runner pins official full-backbone ProteinMPNN at upstream commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`:

- `protein_mpnn_utils.py` SHA256 `74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b`
- `vanilla_model_weights/v_48_020.pt` SHA256 `c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd`
- CPU, `augment_eps=0`, seed 49317.

For each of the 54 unique assayed H-chain sites it will record normalized 20-AA conditional log probabilities under exactly two information sets: wild-type H+L binder only, and the same wild-type H+L plus the **full** wild-type antigen chain A. All residues other than the queried H position remain fixed context. Row scores are predeclared mutant-minus-wild-type log odds. The runner never opens the assay-value column.

## Blindness disclosure

During source-schema debugging in this engine, eight example AbDesign `affinity` values were printed to the terminal before any new ProteinMPNN fallback prediction existed. They were not used to choose the cohort, PDBs, positions, model, information sets, score, seed, hyperparameters or metrics; those were already frozen independently. No further AbDesign outcome values will be inspected until the blind ProteinMPNN prediction artifact is committed. This disclosure is preserved rather than claiming perfect operator blindness.

## Decision log

**FACTS:** all 658 frozen mutations map exactly to the standardized wild-type refined structures; no outcome is present in the blind manifest; official ProteinMPNN source/weight hashes are pinned.

**FAILURES:** all 14 AbDesign systems are protected-family tainted under V6, so this benchmark cannot provide independent family confirmation or rescue the failed paired-data gate.

**HYPOTHESIS:** full-complex ProteinMPNN may rank these measured ELISA mutation outcomes differently from binder-only ProteinMPNN.

**NOVELTY CLAIMS:** NONE.

## Blind prediction completion

After the cohort and runner above were frozen, the official baseline completed successfully for all **54 unique sites / 658 rows / 14 complexes**. The artifact reports `assay_outcomes_read=false`, `model_selection_performed=false`, and `original_validation_or_final_holdout_used=false`; all 20-AA vectors normalize within floating-point tolerance and all 658 row scores are finite and uniquely keyed.

Blind prediction SHA256: `d8e86a9309b1ff89e86044803113939c13963a5ba179fcb70b64f87534a3ac3b`.
