# V5 independent-binder competing-pose gate decision — 2026-10-07

Status: **NEGATIVE. V5 POSE GATE FAILS 0/9 FAMILIES. BASELINE GATE REMAINS CLOSED. NOVELTY CLAIM: NONE.**

The V5 source/family gate succeeded prospectively, yielding 10 clean records in 9 transitive binder-specific family components under the unchanged both-chain/domain exclusion rule. One representative per family was then frozen before docking: `22XC`, `7N3T`, `7ZRV`, `8SK7`, `9DIS`, `9DNN`, `9HAC`, `9HAD`, `9S83`.

## Execution

The score-blind pose protocol in `docs/EXTERNAL_BINDER_POSE_GATE_V5_20261006.md` was executed locally with official LightDock `1.0.0rc2`, Python 3.11, the frozen seed `49317`, ten-swarm request, 30 glowworms, 20 `fastdfire` steps, two CPU cores, native interface restraints, and the frozen first-swarm 30-pose audit. The local WSL host lacked a system C/C++ compiler; a user-space `ziglang==0.16.0` compiler was used only to build LightDock's `freesasa`/`ProDy` dependencies. No docking parameter, source structure, residue mask, physical threshold, or sequence-model score was changed.

The earlier single GitHub Actions run `37505829491` remains an execution-path failure before docking and is not counted as scientific evidence. It was not relaunched. The local execution was used instead after the path bug had been fixed.

## Frozen result

All nine representatives produced 30 generated swarm-0 poses, for **270 audited candidates total**. **0/270** passed every physical gate and therefore **0/9 independent families** produced an eligible competing pose. The preregistered family threshold was >=5/9, so the aggregate status is `V5_POSE_GATE_FAIL_LT5_FAMILIES`.

Every family also passed the G0 null check: the 50 A dissociation control had zero contacted design positions. No ProteinMPNN, LigandMPNN, RedNet, AntiFold, ESM/PST, successor, CIGAT or architecture score was used for pose selection or generated after this gate failed.

Across the 270 candidates, failure reasons overlap and therefore do not sum to 270:

- C-alpha contact-retention failure: **259/270**
- severe interchain clash (<2.2 A) failure: **247/270**
- heavy-contact-retention failure: **236/270**
- C-alpha interface-burden failure: **162/270**
- heavy-contact-burden failure: **160/270**

No candidate failed because it was insufficiently distinct after passing the contact/clash constraints; the dominant problem is that the fixed LightDock hard-decoy protocol does not simultaneously preserve the same design-position target contacts and all-atom plausibility.

## Per-family result

| PDB | family | candidates | eligible | primary G- |
| --- | --- | ---: | ---: | --- |
| 22XC | `4622345b9ec4b15be5d2` | 30 | 0 | none |
| 7N3T | `8c4651ffdddeed370177` | 30 | 0 | none |
| 7ZRV | `56fc9eddf26a2cbbaae2` | 30 | 0 | none |
| 8SK7 | `1e12b536885a552a6c3f` | 30 | 0 | none |
| 9DIS | `1f4ead6f139b8cd71434` | 30 | 0 | none |
| 9DNN | `213499543e8d1cf588ef` | 30 | 0 | none |
| 9HAC | `9ed7cd8a74e06d26e645` | 30 | 0 | none |
| 9HAD | `bd324e013152548d8fee` | 30 | 0 | none |
| 9S83 | `ffd0540d82e0267b23cf` | 30 | 0 | none |

The machine-readable aggregate and every per-family audit, including every generated candidate SHA256 and rejection reason, are preserved under `results/external_binder_pose_v5_20261007/`.

## Scientific consequence

The current project still lacks a defensible independent multi-family cohort of same-target, same-native-binder-backbone, contact-retaining alternative poses. Therefore the narrow pose-specific amino-acid-preference question remains **untestable under the frozen V5 data/generator protocol**, not disproved biologically.

The predeclared `docs/EXTERNAL_BINDER_BASELINE_GATE_V5_20261006.md` must remain unexecuted. Running ProteinMPNN on G0/no-contact poses or on post-hoc relaxed V5 candidates would change the scientific question after observing the data.

Any future competing-pose attempt must be a newly versioned prospective protocol/source. It may use a different independently justified docking/decoy generator, but it must be frozen before candidate metrics and cannot rescue these V5 candidates by relaxing contact/clash thresholds. If the architecture track proceeds, it should treat this result as a data limitation and use assay-backed sequence-utility evidence rather than claiming that V5 validated a pose-conditioned sequence mechanism.

**Novelty claim: NONE.**

## LightDock restraint/swarm implementation note

The frozen CLI used `lgd_setup.py ... -s 10 -g 30 ... -r restraints.list`, exactly as preregistered. In LightDock `1.0.0rc2`, active restraints override the final fixed swarm count through the default `swarms_per_restraint=20`; with the three active receptor restraints the generated `setup.json` records `swarms=60`, not 10. This behavior was discovered during result verification and was **not** changed post hoc. The preregistered analysis audits only the 30 conformations from `swarm_0`, so the analyzed candidate count remains exactly 30 per family. Nevertheless, the documentation must treat the run as execution of the frozen CLI rather than claim a literal 10-swarm final setup. A future protocol must explicitly pin `--swarms_per_restraint` or verify `setup.json` before docking if literal swarm count is scientifically material.
