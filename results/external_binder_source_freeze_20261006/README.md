# External binder source freeze — 2026-10-06

Status: **score-blind source checkpoint; NOT family-cleared and NOT pose-cleared**.

No model probability, loss, generated sequence, architecture score, validation score, or final-holdout score was used to construct these candidate pools. The pools exist only to make the next family/domain gate finite and reproducible.

## CAPRI Scoreset v2022

Official source: https://scoreset.org/index.php?browse

The official browse snapshot downloaded on 2026-10-06 had SHA256 `340ae798d09f8f0312396ced7e59feac02cd716893a14edb3b65b70996ae368a`. The official page contains 96 targets; the repository parser uses only source metadata.

Frozen source rule: require CAPRI target stoichiometry `AB`, exactly one interface, both reported chains at least 40 residues long, and a parseable receptor:ligand chain mapping. If two CAPRI target IDs use the same native PDB, keep only the lower target ID. Sort by numeric target ID and freeze the first 32 unique-PDB candidates; only 29 satisfy the rule, so all 29 are retained. CAPRI receptor is provisionally the **target** and ligand the **binder** for this generic-PPI check. This role convention is not a biological binder claim.

Result: 96 targets parsed, 29 source candidates frozen, 67 source-filter rejections preserved in `source_manifest.json`.

No CAPRI decoy coordinates have been selected or model-scored. Wrong-pose eligibility will require same-sequence/same-backbone mapping and retained target contact at the same binder design positions under a separately frozen physical rule.

## SAbDab2 single-domain antibody + protein antigen

Official source: https://sabdab.opig.stats.ox.ac.uk/

Frozen live API query:

`https://sabdab.opig.stats.ox.ac.uk/api/frontend/antibody-instance-search?antibody_type=SD-H&antigen_type=PROTEIN&released_after=2024-01-01&limit=500&offset=0&order_by=id`

The 2026-10-06 response snapshot had SHA256 `d60eb9b7a70845e6be04644916bd601d58243f0a4f71e99e2d92b07d87d6dbf6`. The API reported 1,364 matches; this bounded audit examines exactly the first 64 returned records and does not silently continue to later pages.

Frozen source rule within that 64-record window: require an `SD-H` antibody with no light chain, exactly one protein antigen binding, canonical target and binder sequences of at least 40 residues, unambiguous PDB/chain mapping, and a unique `(PDB, binder chain, target chain)` triple.

Result: 19 native source candidates frozen and 45 source-filter rejections preserved. These 19 are **not** yet family/domain independent and **not** yet coordinate/pose qualified.

For versioned provenance, the official SAbDab2 Machine Learning Dataset Zenodo record `22019991`, version `0.2.0`, published 2026-08-20, is recorded as a reference release. Its Zenodo record metadata reports CC-BY-4.0. The live API snapshot is still treated as a dated snapshot rather than an immutable database release.

## Guardrails

- Historical validation and final-holdout records are exclusion anchors only; they are never scored for selection.
- Both target and binder chains must pass the same project-wide domain-aware homology relation before any candidate can be called independent.
- All 26 frozen Dockground family components are exclusion anchors.
- Coordinate completeness, physical plausibility, same-design-position contact retention, and deterministic wrong-pose choice are later gates.
- Native NLL, docking quality, or source membership is not evidence of experimental binding improvement or novelty.
- NOVELTY CLAIMS: **NONE**.
