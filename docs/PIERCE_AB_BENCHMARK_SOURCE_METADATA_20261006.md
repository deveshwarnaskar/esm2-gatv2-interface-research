# Pierce antibody docking benchmark 5.5: bounded source metadata

Checked 2026-10-06, before importing any of its structures or scoring a sequence model. Primary [source repository](https://github.com/piercelab/antibody_benchmark), [case manifest](https://github.com/piercelab/antibody_benchmark/blob/master/antibody_antigen_cases.txt), [benchmark study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8178184/).

The public repository exposes a 288-entry Git tree, including native bound antibody and antigen files (`pdbs/<complex>_r_b.pdb`, `pdbs/<complex>_l_b.pdb`), unbound partners, and a 67-case text manifest. The manifest rows contain complex PDB/chain labels, antibody and antigen names, unbound component structures, interface RMSD, buried-area estimate, docking difficulty, and an `X` marker for additions to the older benchmark.

Manifest counts verified from the 67 rows: 44 rigid, 20 medium, 3 difficult; among the 41 `X` rows, 23 rigid, 15 medium, 3 difficult. Labels are docking conformational-difficulty labels, not binder-design outcomes. A few target names repeat (e.g. HA, TNFα, lysozyme, uPA, IL-13), so row count is **not** family count. `6EY6` is PorM and requires explicit CAPRI T123/T124 family-overlap review.

The repository is a compact, accessible native-structure source. It **does not itself supply** same-backbone, contact-retaining wrong poses, measured binding design outcomes, or clean separation from any model's historical training corpus. Its old PDB dates make contamination especially important for pretrained baselines. It cannot be promoted to an independent confirmation cohort from metadata alone.

## Bounded next screen for the data branch

1. Record exact manifest commit/blob SHA and a score-blind exclusion list against every historical Train, exposed validation, and final-holdout family/domain/interface; use target sequence and domain clusters plus binder lineage, not just PDB identifiers or names. Keep all exclusions.
2. From remaining families, predeclare a deterministic small source subset and exact native positions and pose source, then audit structure completeness, chain mapping, contact retention and clashes before any sequence-model score.
3. Prefer independently generated docking poses in a separate archive where the candidate binder backbone can be rigidly mapped to the native bound backbone. A generated rigid-body pose should be labeled derived, with its own prospective generation and eligibility protocol. The CAPRI T050 thresholds/result stay unchanged.
4. Only after multiple family-clean eligible pairs exist, compare complex ProteinMPNN/LigandMPNN and other matched sequence-design baselines. Else document that the data gate remains closed.

No experiment, sequence score, new architecture, or novelty finding is claimed here.
