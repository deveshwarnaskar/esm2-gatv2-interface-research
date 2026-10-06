# CAPRI T050 source-derived competing-pose screen — 2026-10-06

Status: **Gate B failed prospectively. No contact-retaining, clash-free competing pose passed. No baseline sequence score was read.**

The thresholds and deterministic selection rule were frozen first in `docs/EXTERNAL_T050_POSE_GATE_20261006.md` at commit `40d335fca9a517be15b0b5dee5a0ca89b3b4f663`. The only later code change (`d772d02`) fixed CSV bookkeeping by keying source rows on unique CAPRI identification strings rather than the non-unique per-predictor `model` field; no physical threshold changed.

## Frozen sources

- Native T050 PDB SHA256: `74879451106f045653f4824c297460ae493385282a2aa37803412fb5cc1083b7`.
- CAPRI predictor PDB.gz: 27,578,352 bytes, SHA256 `c158b2cf09628c8189f09398366e4f8663cd1797c5efc08d4b629666992f980f`.
- CAPRI predictor CSV: 75,833 bytes, SHA256 `7b5f75e246433f1b7bbddb55177b14ba4595fb085a8f45e325ec9d572814a160`.
- 357/357 predictor models were scanned. CAPRI classification/DockQ was recorded but never used for eligibility or tie-breaking.

## Native endpoint

The frozen native interface yields **12 design positions** on binder chain C, defined before source-pose selection by simultaneous native C-alpha contact <=8 A and heavy-atom contact <=5 A. Native interface burden is 27 C-alpha target-binder edges and 49 heavy-atom residue-pair contacts; native severe-clash count at <2.2 A is zero.

## Result

**0/357 source models produced an eligible G-.** After sequence mapping and rigid source-pose transfer onto the unchanged native binder backbone:

- 308 models reached C-alpha geometry evaluation.
- Only 10/308 retained C-alpha target contact at all 12 frozen design positions.
- Of those 10, four already failed the frozen 0.5x–2.0x C-alpha interface-burden range, leaving six for heavy-atom checks.
- All six heavy-atom-checked poses failed: six had at least one severe target-binder heavy-atom clash <2.2 A; one of those six also retained heavy-atom target contact at only 75% of design positions, below the frozen 80% threshold.
- The closest clash-count case still had 5 severe atom-pair clashes and only 75% heavy-contact retention. Two models had exact native-matched aggregate C-alpha/heavy contact counts and 100% design-position C-alpha/heavy retention, but each still had 11 severe clashes after transfer. These are preserved failures, not selectively rescued examples.

Rejection reasons are non-exclusive. Across all 357 models the audit records: 298 `ca_design_contact_retention`, 85 `ca_interface_burden`, 23 `binder_C_mapping_threshold`, 10 `binder_complete_backbone_mapping`, 5 `binder_fit_rmsd`, 8 `target_A_mapping_threshold`, 3 `target_fit_rmsd`, 6 `severe_clash`, 1 `heavy_design_contact_retention`, and 2 `pose_not_distinct_ligand_rmsd` flags.

The deterministic G0 no-contact control succeeded: a 50 A outward native-binder translation leaves zero target C-alpha edges and zero contacted frozen design positions. G0 is a dissociation control only and is not substituted for the failed competing-pose endpoint.

## Decision

T050 fails the prospective competing-pose data gate. Thresholds are not relaxed and the ten full-C-alpha-retention poses are not post-hoc reselected. Because the bounded SAbDab2 source window also yielded zero family-clean binder-specific records and T050 was the only family-clean binder-specific CAPRI lead, this branch currently has **no independently screened binder-specific cohort with a physically eligible contact-retaining G-**.

Therefore Gate C pose-specific ProteinMPNN/other baseline scoring is **not authorized** on this cohort. Running native NLL or a no-contact contrast would answer a different question and cannot repair the missing competing-pose endpoint. This is a negative data result, not evidence for or against binding and not a novelty claim.

Machine-readable full per-model audit: `audit.json` (SHA256 `637b3817b985d1d2592308a62843c0b671ac99f27a241d8d347d1d5d53691dd3`). A second identical rerun produced the same byte hash.
