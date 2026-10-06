# External binder data/baseline engine V2 decision — 2026-10-06

Status: **STOP AT FAMILY GATE. BASELINE GATE NOT AUTHORIZED. NOVELTY CLAIM: NONE.**

V2 was opened prospectively only after the first CAPRI T050 / bounded SAbDab2 attempt failed. The V2 source gate did not change the protected project anchors or the frozen whole-chain/domain homology rule.

## Verified V2 source population

Pierce Antibody Docking Benchmark 5.5 contributed all 67 source cases from repository commit `e788056bbedb4be83fa1f934feb2007ffb18ec59`; two fail complete N/CA/C/O coverage, leaving 65 for family screening.

DeepRank-Ab Zenodo record 17911452 contributed its full 1,443-case reference archive. The archive is hash-verified and 41 references fail complete N/CA/C/O, leaving 1,402 for family screening. The ~18.1 GB docking archive was deliberately not downloaded before family screening.

## Family/domain outcome

The unchanged project relation was applied on both binder and target chains against historical train/validation/final exclusion anchors, post-release/future cohorts, and all 26 clean Dockground family components. Historical validation/final records remained exclusion-only.

Of 1,467 source-level eligible records, 1,462 are anchor-tainted. Every 1,402 DeepRank-Ab record is excluded via its processed antibody/binder chain under the frozen relation to protected project data. Pierce leaves five anchor-clean cases (`6BPC`, `2VIS`, `4ETQ`, `6A0Z`, `3L5W`), but those five are transitively homologous to each other and therefore form **one** candidate family component.

The V2 gate was frozen at **>=5 clean binder-specific family components** before pose work. V2 produces **1**, so the data gate fails.

## Consequence

No DeepRank-Ab docking decoy archive is acquired, no AF3-AQA fallback decoy is opened, and no pose is chosen. No official ProteinMPNN, complex-conditioned ProteinMPNN, LigandMPNN, RedNet, AntiFold, ESM/PST, or successor score is generated. No original validation/final holdout record is scored.

The five clean Pierce records are not promoted to a five-case cohort because doing so would violate the preregistered transitive family rule. The antibody/framework overlap is preserved as a negative finding rather than fixed by weakening the homology threshold.

## What remains unresolved

The project still lacks an independent, multi-family binder-specific cohort that simultaneously provides or can prospectively generate physically plausible, same-native-backbone, contact-retaining alternate poses. Therefore the narrow same-target competing-pose amino-acid-preference question remains untested rather than negative.

The next defensible data attempt, if pursued by a newly versioned protocol, should prioritize **non-immunoglobulin binder scaffolds** (for example designed miniproteins, DARPins/ankyrin-repeat binders, monobodies or other experimentally resolved scaffold classes) whose binder and target chains can first pass the unchanged protected-anchor screen. A decoy method/source must then be frozen before candidate geometry and must retain target contacts at the same design positions. This recommendation is a source-search direction, not a novelty or positive model claim.

Machine-readable evidence:
- `results/external_binder_source_v2_20261006/source_inventory.json`
- `results/external_binder_family_screen_v2_20261006/manifest.json`
- `docs/EXTERNAL_BINDER_SOURCE_GATE_V2_20261006.md`
- `docs/EXTERNAL_BINDER_DATA_PROGRESS_20261006.md`

No Actions workflow was launched because neither V1 nor V2 reached an authorized long-running baseline stage.
