# Data/baseline engine handoff to architecture track — 2026-10-07

## Verified data state

The independent-family bottleneck was solved but the physical competing-pose bottleneck was not.

- Frozen deterministic RCSB source query: 92 experimental entries.
- New V5 source-eligible records: 13; new family-clean records: 6.
- Clean union with locked V4: 10 records in 9 transitive binder-specific family components under the unchanged both-chain/domain exclusion rule.
- V5 family manifest SHA256: `1700ebebf3b6fc87459cddd9ae0ecfb2b4066d0fccfdabe1338f52ebceee639e`.
- Frozen family representatives: `22XC`, `7N3T`, `7ZRV`, `8SK7`, `9DIS`, `9DNN`, `9HAC`, `9HAD`, `9S83`.
- Frozen LightDock pose protocol: `docs/EXTERNAL_BINDER_POSE_GATE_V5_20261006.md`.

## Physical result

All nine families were executed under the unchanged score-blind protocol. Each produced 30 LightDock swarm-0 candidates. **0/270 poses and 0/9 families passed.** Aggregate SHA256: `9e8712673864d0a778666b8c621f0acb531a5ca4eb4e5d29f817b1e5039d4ebb`.

Dominant overlapping failures: design-position C-alpha contact retention 259/270, severe clashes 247/270, heavy-contact retention 236/270, C-alpha interface burden 162/270, heavy interface burden 160/270. G0 was a valid no-contact null in all nine families.

The predeclared baseline gate required >=5 passing independent families, so it was **not executed**. There is therefore no V5 ProteinMPNN/LigandMPNN/RedNet/AntiFold result to interpret. Original validation/final holdout records remained exclusion-only and unscored.

## What this means for the architecture decision

Do not use V5 as evidence that a new pose-conditioned sequence architecture works or fails. V5 establishes a data/generator limitation: the current prospective LightDock protocol cannot create the required same-target, fixed-native-binder-backbone, same-design-position-contact competing poses at multi-family scale.

The exact unresolved capability remains: on family-separated binder/target systems, can target-conditioned per-position 20-AA preferences improve a **binding-relevant sequence decision** beyond binder-only and full-complex established inverse folders while maintaining binder-fold plausibility? Physically controlled wrong-pose behavior can only be an auxiliary diagnostic unless an eligible pose source is prospectively established.

Architecture search should therefore give greater weight to assay-anchored sequence utility and the exact prior-art collision matrix. The current conditional APUIF specification is not authorized by this handoff and novelty remains unproven. If the architecture track needs a wrong-pose endpoint later, it must request a newly versioned decoy/source protocol rather than relaxing V5.

## Frozen evidence to consume

- `results/external_binder_source_v5_inventory_20261006/source_inventory.json`
- `results/external_binder_family_screen_v5_20261006/manifest.json`
- `results/external_binder_pose_v5_20261007/aggregate.json`
- nine per-family audit JSONs under `results/external_binder_pose_v5_20261007/`
- `docs/EXTERNAL_BINDER_BASELINE_GATE_V5_20261006.md` (conditional; unexecuted)
- `docs/EXTERNAL_BINDER_POSE_GATE_V5_DECISION_20261007.md`

Novelty claim: **NONE**.
