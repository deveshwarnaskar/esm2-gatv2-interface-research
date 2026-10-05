# Dockground successor physical-feasibility gate — 2026-10-05

Status: **PHYSICAL AVAILABILITY TARGET REACHED; FAMILY SCREEN STILL REQUIRED.** This is a score-blind data result, not a model result and not a novelty claim.

The gate was predeclared in `docs/DOCKGROUND_SUCCESSOR_COHORT_FEASIBILITY_20261005.md`. The source table yielded 205 single-chain receptor/ligand pairs under the existing hash-only queue rule. The first 20 queue members were conservatively treated as exposed because they were available during the CA/full ProteinMPNN pilot work and were excluded before this successor-data scan.

The scan then consumed unexposed candidates in frozen queue order using the existing Dockground wrong-pose curation rules plus the symmetric full-backbone input check: both `G+` and `G-` had to have minimum inter-chain N/CA/C/O distance at least 1.5 Angstrom. No ProteinMPNN probability, successor probability, loss, or architecture output was constructed or read.

## Outcome

The predeclared target of **48 physical passes** was reached after examining **71 unexposed candidates**. The last consumed queue rank was 91.

Among those 71 unexposed candidates:

- 48 passed all frozen physical gates;
- 19 failed the original Dockground wrong-pose/parse gates;
- 4 passed the original gates but failed the symmetric N/CA/C/O check.

The 20 exposed queue entries are retained separately as `SKIP_CONSERVATIVE_EXPOSURE`; they were not reconsidered for future train/development allocation.

This establishes only that Dockground contains enough candidate matched backbone-level pose interventions to attempt the next leakage-control stage. It does **not** establish 48 independent families, all-atom energetic realism, affinity, binding success, target selectivity, model usefulness, or novelty.

## Provenance

- Full 205-row queue SHA256: `53e0cd74f90cedae86350b1104bc233ef188fb26222600b39407f46b1301247b`.
- Conservative exposed-20 list SHA256: `310f04bcfea0c36edbf8f7c7dfee896be33f1736ef55580eca39b63d7ec7d1ed`.
- Source HTML SHA256: `739454b1b4ce61578b7bf699d459b8ea6ae8c3e43b72e6b102a41407fe63767b`.
- Dockground Set 2 archive SHA256 already verified in the matched-baseline workflow: `aae9fcd72a6b27b907dca630d148e68622bceef1154326acdc1535bd4596087d`.
- Scan-record JSONL SHA256: `9ce084487d8f1fc986b7e5560007c78fb8d749594d3d30e97d584364a53822a3`.
- Summary JSON SHA256: `2ed7c6cb65a30bb3650b13ec13819c1819e14f59d8561552ca5bc301f58643e5`.

Every physically successful record retains the nested tar, receptor PDB and decoy PDB SHA256 hashes; selected wrong-pose index and metrics; G+ design positions; reference interface counts; and symmetric N/CA/C/O minima.

## Next gate

Do **not** train yet. Run the separately predeclared family/domain screen in `docs/DOCKGROUND_SUCCESSOR_FAMILY_SCREEN_20261005.md` against the 444 historical anchors, the scored 64-family post-release cohort, the scored 18-family future cohort, and all 20 exposed Dockground entries. Only clean transitive components may become candidates for a later deterministic train/development split.

PR #5/#6 negative evidence remains preserved. The original PR #5 validation and final holdout were not model-scored or used for architecture selection in this gate.
