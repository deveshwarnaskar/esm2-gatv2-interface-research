# Actual multichain native-PDB smoke test — 6 October 2026

**Scope:** parser/geometry integration only. No wrong pose, family clearance, model scoring, binder sequence design, or novelty result. This is not a prospective CAPRI example admission.

Source: [RCSB 3R2X native PDB](https://files.rcsb.org/download/3R2X.pdb), the designed HB36.3/HA entry labeled T050 by [CAPRI v2022 metadata](https://scoreset.org/scoreset.json). Raw RCSB response: 799,227 bytes, SHA256 `d2640936ee3755c5a1e1eb8b2895c77c61a5cb4a7ffee15245ec4a5c7df0a43f`. The local text-normalized parser copy was 799,150 bytes, SHA256 `1ed633df81cc056d8c2e73fb41c11946cca47afa45f6a707a4321450eabe903e`; the two byte streams are **not interchangeable** for provenance. No source archive or decoy was downloaded for this smoke test.

CAPRI source describes receptor chains `AB` and ligand chain `C`. Parsing RCSB 3R2X produced 322 residues in A, 171 in B and 82 in C, each with N/CA/C/O under the selected PDB model/altloc rules. At CA ≤8 Å, 13 chain-C positions contact target A/B. On a native-versus-itself comparison at the first five contacted chain-C PDB author residue IDs (47, 48, 49, 57, 60):

| Check | Observed |
|---|---:|
| Binder backbone RMSD after its own alignment | < 1e-10 Å |
| Target A+B backbone RMSD after its own alignment | < 1e-10 Å |
| Target displacement after binder alignment | < 1e-10 Å |
| Retained CA contact positions | 5/5 |
| Retained heavy-atom contact positions, 5 Å threshold | 4/5 |

The one 5 Å heavy-contact miss emphasizes that CA and heavy-atom masks are different, even on an identical pose. The first design position contacts target `B:18` and `B:19` by CA, demonstrating that target chain IDs survive in output. This baseline identity check verifies coordinate alignment and chain-aware contact reporting on a real multichain PDB; it says nothing about the suitability of the CAPRI decoys or the binder's designability.

Command shape: `python scripts/audit_pose_pair_invariance.py 3R2X.pdb 3R2X.pdb --binder-chain C --target-chain A --target-chain B --design-residue 47 --design-residue 48 --design-residue 49 --design-residue 57 --design-residue 60`. The external data engine should use the official CAPRI coordinate release and record its own exact hashes/mappings before testing a source-supplied alternate pose; RCSB native coordinates may not be identical to a processed CAPRI file.
