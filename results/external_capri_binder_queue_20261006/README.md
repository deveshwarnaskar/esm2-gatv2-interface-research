# CAPRI binder/assembly source queue — 2026-10-06

Status: **SOURCE + CHAIN MAPPING FROZEN; NO FAMILY CLEARANCE, NO DECOY SELECTION, NO MODEL SCORING.**

The queue is derived from the official CAPRI Scoreset v2022 JSON using the already-frozen inclusive rule `interaction_type ∈ {antigen/antibody, nanobody binding, artificial binding}`. Official `scoreset.json` was 119,938 bytes with SHA256 `8181735d759aedd687282015173479a0b7c225090845bc98905239915e58602e`. It reproduces the 10-record queue and 17,159 reported decoys exactly.

Source archives downloaded on 2026-10-06:

- `Scoreset_v2022_Info.tar.bz2`: SHA256 `dbad41f979fc805178c441d947fcc16e9c7e0161574649b60a23bcaa80be24d5`.
- `Scoreset_v2022_Targets.tar.bz2`: SHA256 `dcdfb2a54c14fd486241bee928776954d4c9ce531211d597b855b7b671b5bba2`.

All interface chains named by CAPRI are present in the extracted native target PDBs and have complete `N/CA/C/O` backbone atoms at every parsed standard amino-acid residue. This is only native-coordinate compatibility; it says nothing about decoy physical suitability.

| Target | Native | CAPRI chains | Source semantic review | Immediate status |
|---|---|---|---|---|
| T042 | 2WQH | B:C | designed homomeric/self-assembly, not binder-specific | conditional generic assembly only |
| T050 | 3R2X | AB:C | HB36.3 designed HA binder | continue to family gate |
| T053 | 4JW2 | B:A | artificial designed complex; binder semantics ambiguous | conditional generic check |
| T054 | 4JW3 | A:C | artificial designed complex; binder semantics ambiguous | conditional generic check |
| T088 | 6R60 | B:A | synthetic self-assembly, not binder-specific | conditional generic assembly only |
| T096 | 4XL5 | A:C | source-described eGFP binder | continue to family gate |
| T097 | 4XVP | C:F | source-described eGFP binder | continue to family gate; same target family as T096 expected |
| T123 | 6EY0 | A:E | PorM/nanobody | continue to family gate |
| T124 | 6EY6 | A:B | source says nanobody, but target-file B is PorM-like and ligand range duplicates receptor-domain range | **blocked: source/coordinate binder mapping unresolved** |
| T165 | 6VN1 | A:HL | antigen + conventional two-chain antibody | valid source semantics, but not primary single-binder-chain queue |

The exact source fields, sequences, residue/atom completeness, source-file hashes and notes are in `manifest.json` (SHA256 `0898cff243e9841b4cdc1e469fdc24fdd4af4ac722d4826b69518b99bda8de7e`). No source label is treated as family independence or evidence of affinity/function.

Next: apply the frozen project domain-aware homology relation to **every receptor/target chain and every ligand/binder chain**, against historical train/validation/final exclusion anchors, PR #6 cohorts and all 26 frozen Dockground family components. Preserve whole candidate-family taint. No decoy/model scoring before that screen.

NOVELTY CLAIMS: **NONE**.
