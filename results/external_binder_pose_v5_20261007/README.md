# External independent-binder V5 pose audit

Status: **V5_POSE_GATE_FAIL_LT5_FAMILIES — 0/9 families, 0/270 eligible poses.**

This directory preserves the complete score-blind physical audit for the nine frozen V5 family representatives. Each representative generated 30 LightDock `1.0.0rc2` swarm-0 conformations under the prospectively frozen protocol. Every per-pose SHA256 and rejection reason is stored in the corresponding audit JSON.

The aggregate result is `aggregate.json` (SHA256 `9e8712673864d0a778666b8c621f0acb531a5ca4eb4e5d29f817b1e5039d4ebb`). It reports no missing representatives, zero passing families, no development/confirmation split, and no sequence-model outputs read.

Global overlapping failure counts across 270 candidates: C-alpha contact retention 259, severe clash 247, heavy-contact retention 236, C-alpha interface burden 162, heavy-contact burden 160. All nine G0 null controls have zero contacted design positions.

Because the frozen threshold was >=5 passing independent families, the matched ProteinMPNN/LigandMPNN baseline gate remains closed. Native NLL or sequence-model scores were not generated on these poses.

`SHA256SUMS` pins the aggregate and all nine per-family audit files. The original generated coordinates remain reproducible from the frozen RCSB source hashes, LightDock version/settings/seed and preparation code; the audit JSONs retain each candidate coordinate-file hash and physical metrics.

Novelty claim: **NONE**.

## LightDock restraint/swarm implementation note

The frozen CLI used `lgd_setup.py ... -s 10 -g 30 ... -r restraints.list`, exactly as preregistered. In LightDock `1.0.0rc2`, active restraints override the final fixed swarm count through the default `swarms_per_restraint=20`; with the three active receptor restraints the generated `setup.json` records `swarms=60`, not 10. This behavior was discovered during result verification and was **not** changed post hoc. The preregistered analysis audits only the 30 conformations from `swarm_0`, so the analyzed candidate count remains exactly 30 per family. Nevertheless, the documentation must treat the run as execution of the frozen CLI rather than claim a literal 10-swarm final setup. A future protocol must explicitly pin `--swarms_per_restraint` or verify `setup.json` before docking if literal swarm count is scientifically material.
