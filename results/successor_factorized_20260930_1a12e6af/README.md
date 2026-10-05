# Bounded partial successor: complete 24-run archive

This is an exploratory result on the **228 training / 64 development** split derived only from the original 292 training complexes. The immutable inner manifest SHA256 is `1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`; the original 58-example validation and 58-example final holdout were not evaluated. The inner development set contains 35 diagnostic components. Source matrix: [GitHub Actions run 36671217139](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36671217139), eight successful jobs and 24 five-epoch fits. The [complete aggregate run 36733902302](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36733902302) validated all 24 inputs and published the machine-readable `successor_summary.json`.

Frozen ESM-2 8M, CA 8 Å graphs, adapter after layer 3, AdamW 0.001, batch size 4, mask seed 49317, and seeds 7/17/27 were shared. A negative paired delta in NLL favors the listed adapter over frozen ESM-2. Results average per-example metrics over three seeds, then family-macro average; 95% intervals resample families after seed averaging and do not measure biological binding or full training uncertainty. The ESM-2 family-macro baseline was approximately 2.923930. All 24 complete `result.json` files, including training histories, per-example predictions, and per-seed paired outcomes, are preserved in `runs/<arm>/seed_<seed>/result.json`; `run_index.json` supplies SHA256 checksums and hosted artifact IDs.

| Arm | Parameters | Development family-macro NLL | Delta vs ESM-2 | Family bootstrap 95% CI | Families harmed |
|---|---:|---:|---:|---:|---:|
| Sequence | 61,441 | 2.897023 | −0.026906 | [−0.064911, 0.012808] | 17/35 |
| Pose | 84,033 | 2.909108 | −0.014821 | [−0.039730, 0.009562] | 15/35 |
| Intra | 84,033 | 2.890125 | −0.033805 | [−0.066806, −0.000017] | 13/35 |
| Joint | 229,507 | 2.890447 | −0.033483 | [−0.072413, 0.004590] | 13/35 |
| Sequence wide | 229,441 | 2.891423 | −0.032507 | [−0.063054, −0.002173] | 12/35 |
| Pose wide | 229,776 | 2.908028 | −0.015902 | [−0.050456, 0.019176] | 18/35 |
| Intra wide | 229,776 | 2.892874 | −0.031056 | [−0.063072, 0.001638] | 14/35 |
| Pose mean | 84,033 | 2.910254 | −0.013676 | [−0.038424, 0.010326] | 15/35 |

| Direct comparison (left minus right NLL) | Mean delta | Family bootstrap 95% CI |
|---|---:|---:|
| Joint − sequence wide | −0.000976 | [−0.015367, 0.012265] |
| Joint − intra wide | −0.002427 | [−0.012352, 0.006607] |
| Joint − pose wide | −0.017581 | [−0.044832, 0.007889] |
| Pose − sequence | 0.012085 | [−0.014398, 0.039110] |
| Pose − intra | 0.018984 | [−0.005038, 0.044201] |
| Pose − pose mean | −0.001145 | [−0.002159, −0.000290] |

The strongest small adapter was **binder intrachain only**. Widening the sequence-only channel gave a similar mean and a family-bootstrap interval just below zero against ESM-2; joint did not show an incremental gain over either wide single-channel control. The narrow pose versus pose-mean operator difference is small and does **not** demonstrate physical pose utility. Nominal trainable parameter matching also overstates the effective pose capacity: target hidden states are identically zero in that branch, so the target-state components of its input projections cannot receive signal. The arm input information differs as specified, and the confidence intervals overlap for several direct comparisons. There is no established target-interface benefit, binding benefit, or new architecture claim.

The fixed 64-example training probe also argues against a simple trainable-capacity bottleneck: joint averaged train-probe delta −0.067904 versus development −0.033483, pose-wide −0.052573 versus −0.015902, sequence-wide −0.057794 versus −0.032507, and intra-wide −0.052894 versus −0.031056. Larger arms fit the probe more strongly without a corresponding development gain. This does not diagnose every optimization or sample-size effect, but supplies no evidence to scale past ESM-2 8M for mechanism development.

The prespecified matched wrong-pose control could not be run. Rigorous rigid-body matching failed the 200/50/25 feasibility gate across V1–V4; the best V4 retained only 63/228 training and 17/64 development complexes. Preserve those negative audits and do not substitute an unmatched shuffle or relabeled target indices. Independently supplied alternative physical poses or a separately developed docking dataset would be required for a meaningful native-versus-wrong-pose test.

**Next exploratory decision, before seeing any new model outcomes:** assess a sequence-plus-intrachain adapter with the pose branch removed at hidden width 101 (229,575 parameters, 68 more than joint). Train seeds 7/17/27 for five epochs on the same inner split and budget; compare paired family NLL against joint, intra wide, and sequence wide, and report all outcomes even if negative. This tests whether target sequence adds useful information to binder fold. It cannot rescue the physical pose claim, and adaptive use of the same inner development split is not independent confirmation. Do not advance to larger ESM-2 or the original validation/final holdout on this evidence.
