# Polar-satisfaction gate: public-data admission result — 2026-10-10

Status: BLOCKED_REQUIRED_MECHANISM_FIELDS. No biological gate result; no model trained; novelty claim NONE. Frozen protocol commit: 533b9dcb9d2079be71a609d2ce169ef914524518. This status is a data/runtime limitation, not evidence against the physical mechanism.

## Completed

Downloaded and SHA256-pinned the experimental-data archive (244,495,464 bytes), computational-analysis archive (72,074,840 bytes) and main supplement (65,485,326 bytes) from the Cao 2022 public release. Main archive contains native SSM-parent models; downloading all 68 GB of structures is NOT established as necessary. Counts from human development correlation tables, using identities/schema only:

| Target | Rows | Parent identities | Unique sequence positions |
|---|---:|---:|---:|
| CD3delta | 7,851 | 7 | 66 |
| TGFbeta | 6,060 | 5 | 64 |
| IL-7Ralpha | 9,035 | 23 | 64 |

These are raw schema counts, not eligible-pair counts or successes. No experimental binding effect signs were evaluated.

## Why the exact frozen gate cannot run yet

The per-mutant correlation tables provide measured effect bounds, mutation identities and Rosetta energy changes, but no documented buried-unsatisfied-polar atom count or matched contact molecular surface. sc_sasa is not substituted for CMS. The SSM score table contains ddg_no_repack and total energies only. The source SSM scoring XML explicitly outputs only those energies; it does not output U or CMS. The computational-analysis README explicitly calls that archive purely in-silico data; its CMS figure cannot substitute for matched experimental mutant scores.

No Rosetta executable or PyRosetta is installed. The released SSM XML also references an author-machine absolute relax-script path, so an exact original rescoring environment has not been recovered. A reproducible mutation/rescoring workflow may be possible from the small parent-model release, but it is a new source/environment-recovery task, not a completed cheap numerical gate. No invented side-chain poses or polarity proxies were used.

## Frozen decision

Record BLOCKED_REQUIRED_MECHANISM_FIELDS, preserve thresholds and leave performance unevaluated. Do not call the chemistry successful or failed. Additional work would need a pinned physical scorer, matching mutant/parent states, and U/CMS values before the original >=200 pairs and >=20 positions per family eligibility check can be calculated.

## Concurrent work

Other model's experimental-residual target-switch freeze was inspected at eebe301a321837341f94afd9d2a09e5d3203d4f6. Its branch remains unchanged by this agent. Independent algebra audit confirms residual target-switch errors are an exact translated direct-regression objective for translation-invariant losses. The numerical check is not biological evidence, and no exact historical conjunction has been established.

All work is isolated on research/polar-gate-and-residual-audit-20261010. PR #5/#6, active bZIP branch, original validation/final holdout and V8 confirmation were untouched.

Machine-readable evidence: results/polar_data_admission_20261010/result.json and results/residual_target_switch_algebra_20261010/result.json. Reproduction script uses source archives and reads identities/schema only. Search primary source: Meli et al. 2021, doi:10.1186/s13321-021-00536-w (experimental affinity delta-learning; broad collision, not exact conjunction).
