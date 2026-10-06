# External binder source V2 inventory — 2026-10-06

Status: **score-blind source inventory frozen; family/domain clearance not yet assigned. No sequence-model score read.**

This checkpoint follows `docs/EXTERNAL_BINDER_SOURCE_GATE_V2_20261006.md`. It does not reopen or relax the failed T050/SAbDab2 gates.

## Pierce Antibody Docking Benchmark 5.5

- Official repository: `https://github.com/piercelab/antibody_benchmark`.
- Frozen repository commit: `e788056bbedb4be83fa1f934feb2007ffb18ec59`.
- `antibody_antigen_cases.txt` SHA256: `8f2d2bb7a3fc186145d4bd4e932103fe1e3d126cd05fc432c2baa6168add3790`.
- Source rows: **67** = 44 rigid, 20 medium, 3 difficult.
- Every row has the expected bound antibody (`*_r_b.pdb`) and bound antigen (`*_l_b.pdb`) file.
- All parsed sequences are canonical under the project residue mapping.
- **65/67** cases have complete N/CA/C/O on every parsed bound-chain residue. `1E6J` and `6AL0` fail this source-level complete-backbone requirement and are preserved as rejections rather than repaired.
- Binder chain multiplicity: 54 cases have two bound antibody chains and 13 have one. Target multiplicity: 55 have one antigen chain, seven have two, three have three, and two have six.
- Repository README states CC-BY-4.0 and defines `r` as antibody and `l` as antigen; bound and unbound partners are provided, but unbound partners are not wrong-pose negatives.

## DeepRank-Ab reference source

- Official Zenodo record: `https://zenodo.org/records/17911452`.
- Record title/version/date: `DeepRank-Ab dataset`, version `1`, published `2025-12-12`, CC-BY-4.0.
- Zenodo API snapshot SHA256: `17c92ac34040eae078bd61fb0f19c5dc788927d2af1c3dcd9fa554b70a8cc833`.
- `reference.tar.gz`: **96,421,980 bytes**, official MD5 `45aff186894960c47c1b0178cbbc3da9`, local SHA256 `e2915e54fd7431b30898e7dbb341d74ccfcd84123747113c237cad608f8a9f8d`.
- The archive contains **1,443** `*_matched.pdb` reference complexes. All parse with exactly two source chains, stored in order `B|A`; no parse errors occurred.
- **1,402/1,443** reference complexes have complete N/CA/C/O on every parsed residue; 41 incomplete-backbone cases are preserved in `source_inventory.json`.
- There are **26** PDB-ID overlaps with Pierce. On all 26, score-blind sequence comparison verifies DeepRank-Ab chain **A** best matches the Pierce bound antibody and chain **B** best matches the Pierce bound antigen. This supports the source mapping A=binder, B=target for the matched representation; it is not family clearance.
- The DeepRank-Ab code repository was frozen at commit `5631b96fa4a61ed97f9a58fa5b7ae0c3e0f6bb4b` for source documentation. The 18.1 GB balanced docking archive was **not** downloaded at this gate.

## Important representation limitation

DeepRank-Ab matched chain A can combine antibody variable-domain content into a source-standardized binder chain rather than preserving the original heavy/light chain split. Therefore any V2 family hit on chain A is a valid conservative exclusion, but a non-hit would be only provisional and would require original chain-separated source/PDB rescreening before clearance. DeepRank-Ab chain B can similarly represent processed antigen content. No non-hit is silently called independent.

## Next gate

Apply the already-frozen project whole-chain/domain relation to every source candidate against historical train/validation/final exclusion anchors, post-release/PR #6-related cohorts, the future cohort, and all 26 clean Dockground family components. Preserve source-level failures and all anchor exclusions. The V2 protocol requires at least five clean binder-specific family components before a pose cohort can proceed.

Machine-readable inventory: `source_inventory.json` (SHA256 `e0fa2980f22e66b63734fb7ab270ff549540e9d305408fbd0420d70e5a1aa44f`).
