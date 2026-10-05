# Source availability for train-derived physical controls

[Hosted source audit 37186917609](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37186917609) derived the exact locked inner manifest (SHA256 `1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`) from the archived full cohort and confirmed 228 train and 64 development records. The first 12 records' source fields are archived in `inner_source_audit.json`. Their public PINDER 2024-02 holo monomer PDB URLs and expected SHA256 hashes are present. The train-only pilot retrieved and verified the exact bytes, then found that these PDBs are **Cα-only**. Their all-atom utility was incorrectly assumed in the initial source audit. Experimental all-atom structures require a separate verified retrieval and residue/pose mapping. The original validation and final holdout were not read or scored.
# Follow-on metadata inventory

See `UNUSED_TRAIN_INVENTORY.md` and `unused_train_inventory.json` for the repaired score-blind PINDER Train candidate inventory. The 400 sampled rows are not yet certified as independent families or all-atom structures.

The fixed first-120 observed-sequence pilot is in `TRAIN_SEQUENCE_SCREEN.md` and `train_family_sequence_screen.json`; 27 provisional components remain before domain and experimental-coordinate gates.

The deposited 1NKW atom check is archived in `experimental_atom_audit.json` (initial mapping failure) and `experimental_atom_audit_corrected.json` (unique matching chains, but Cα-only deposited atoms). See `LIGHTDOCK_FINDINGS.md`.

See `TRAIN_DOMAIN_SENSITIVITY.md` for the 30% identity sensitivity and shuffled null calibration; the extra gate flags nearly all shuffled controls and does not certify family independence.

See `TRAIN_EXPERIMENTAL_ATOMS.md` and `train_experimental_atom_screen.json` for the 27-component deposited atom screen (22 atom-viable, still provisional pending full-index transitive family exclusions).

The first full-index pair-component screen overconnected unrelated partners: see `FULL_INDEX_OVERCONNECTION.md` and `train_full_index_components.json`. It is preserved as a negative control and is not used to label all 27 as homologs.

The per-chain full-index alias audit leaves one atom-viable, metadata-unblocked Train pair for physical-control method development; see `TRAIN_CHAIN_FAMILY_ALIASES.md` and `train_chain_family_aliases.json`.

The full fixed-400 source screen is in `TRAIN_FULL400_SEQUENCE_SCREEN.md` and `train_family_sequence_screen_full400.json` (56 provisional components). The all-atom 2FYL docking pilot's 0/30 clash failure and complete generated poses are in `EXPERIMENTAL_LIGHTDOCK_FINDINGS.md`, `experimental_lightdock_audit.json` and the reconstructable `experimental_lightdock_pilot.zip.part00`–`part04` archive (concatenate in order; ZIP SHA256 `b9ad77552e2fd3b2690b8fc6139adb05f7115d0c1491c81815cac6b46537c23b`).

The explicitly exploratory bounded translation of those 30 poses also yielded 0/30: see `EXPERIMENTAL_LIGHTDOCK_TRANSLATION.md` and `experimental_lightdock_translation.json`. All 300 clash-free shifts lost too many heavy contacts. The original docking failure remains unchanged.

The fixed-400 deposited-atom screen found 48/56 all-atom viable provisional representatives before the full-index family-alias gate. See `TRAIN_FULL400_EXPERIMENTAL_ATOMS.md` and `train_experimental_atom_screen_full400.json`.

The fixed-400 full-index per-chain alias audit collapses 56 representatives to four groups; only three atom-viable singleton groups are unblocked. See `TRAIN_FULL400_CHAIN_ALIASES.md` and `train_chain_family_aliases_full400.json`. This is not a coverage-qualified cohort.

The broad full-index prefilter produced 145 metadata/alias-disjoint Train pairs before observed-sequence and atom gates. Its unusually large transitive same-family collapse needs a diagnostic before biological interpretation: see `BROAD_TRAIN_PREFILTER_FINDINGS.md` and `full_index_train_prefilter.json`.

The equal-budget all-atom pilots on the two additional unblocked groups found one fixed-gate 6RIE pose and no 7OBR pose; total 1/90 across three Train groups. See `SECONDARY_EXPERIMENTAL_DOCKING_FINDINGS.md`, both audit JSONs, and both reconstructable `experimental_lightdock_{6rie,7obr}.zip.part*` archives.

The one passing 6RIE pose is marginal at the 2.2 Å heavy-atom cutoff. Its atom-type and distance sensitivity, which preserves the fixed 1/90 count, is in `EXPERIMENTAL_6RIE_CONTACT_SENSITIVITY.md` and `experimental_lightdock_6rie_contact_sensitivity.json`.

The broad prefilter's sequence screen yielded 107 provisional components; see `BROAD_TRAIN_SEQUENCE_FINDINGS.md` and `broad_train_family_sequence_screen.json`. An exact replay diagnosed the giant alias root as largely transitive across distinct cluster IDs, so the 145-pair prefilter is conservative metadata evidence and its rejected rows are not verified homologs. See `TRAIN_ALIAS_TRANSITIVITY_DIAGNOSTIC.md` and `train_alias_transitivity.json`.

The conservative broad observed-family screen yielded 103/107 atom-viable representatives; see `BROAD_TRAIN_ATOM_FINDINGS.md` and `broad_train_experimental_atom_screen.json`. The separately frozen direct-alias sensitivity selected 400 metadata pairs before sequence and atom screens; see `DIRECT_ALIAS_SELECTION_FINDINGS.md` and `direct_alias_train_inventory.json`.
