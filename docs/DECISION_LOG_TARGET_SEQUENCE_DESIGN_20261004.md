# Decision log: target-conditioned binder sequence design

4 October 2026, PR #6. Evidence and hypotheses are deliberately separated. This supersedes any suggestion that CIGAT, the factorized successor, a gate, or ESM-2 plus structural graph is the final novel model.

| Status | Statement | Consequence |
|---|---|---|
| Fact | The locked post-release 64-family masked-native NLLs are ESM-2 2.701985, PST 8M 2.700833, pose-wide successor 2.699091. Paired uncertainty does not establish CIGAT superiority over PST. | Keep them descriptive; no architecture selection from this cohort. |
| Failure | The 24-run matched successor series and controls did not establish robust joint gain. The native-minus control included zero. | Preserve all results and model definitions in PR #6. |
| Failure | LightDock pilot produced 1/90 permissive-gate poses across three Train families; even that pose contains short heavy-atom contacts. | No claim of physically credible counterfactual training data yet. |
| Data fact | Full-index per-chain alias audit [run 37210537519](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37210537519) succeeded, with 103 atom-viable provisional Train representatives and no direct chain alias blocks against reserved anchors; JSON and checksums archived. | These are candidates for direct sequence/domain and interface-family review, not 103 independent binder families. |
| Prior-art collision | ProteinMPNN multistate weighted logits, PeptideMPNN target-conditioned design, Refold base/correction utility gate, and RedNet contrastive target-conditioned decoding overlap the proposed P0/P1 gate. See [capability audit](TARGET_CONDITIONED_SEQUENCE_DESIGN_CAPABILITY_AUDIT_20261004.md). | Reject this combination as an architecture novelty claim. Do not implement it as a new model. |
| Hypothesis | A family-general sequence-design response to **same-target plausible wrong poses** may be insufficiently measured by existing methods. | Test the established models and data quality before asserting a methodological gap. |
| Novelty claim | **None.** An absence of reporting in searched papers is not proof of a unique mechanism. | Formal architecture and a second exact-mechanism audit are conditional on a demonstrated residual failure and adequate data. |

Next bounded checkpoint: reproduce official ProteinMPNN on a prospectively curated Train-derived set with fixed target and binder-only/complex runs, identical design masks and calibrated per-family statistics. First audit its data compatibility and the official weight/code provenance. Preserve the original validation and final holdout untouched. If no trustworthy pose pairs exist, report only the target-conditioning baseline and data bottleneck; do not train a pose utility model.

## 6 October 2026: V0 contact-retention stop gate

This section records [the complete 27-complex geometry audit](../results/successor_contact_retention_20261006/README.md), not a retrospective edit to the frozen V0 protocol.

| Status | Statement | Consequence |
|---|---|---|
| Data fact | All 27 frozen examples passed backbone and global whole-interface checks; the frozen P0/geometry cache contains 447 design positions. | Preserve the cohort and all score-blind eligibility work. |
| Control failure | At 393/447 (87.9%) native-pose design positions, the wrong pose provides **zero target edges** under the actual 8 Å graph. In 16/27 complexes, every frozen design position has zero wrong-pose edges. | The wrong pose usually moves contact to other binder residues. It is not a matched competing interface at the exact positions used for native AA design. |
| Mechanism fact | For a zero-edge wrong pose the current residual is identically zero, so `P_G-=P0` and `U(G-)=0`; for all matched pose pairs `U(G+)-U(G-)` cancels P0. | A positive V0 loss/endpoint can be explained by native-interface presence rather than pose-specific residue preference. |
| Decision | Stop three-seed V0 training **for the claimed novelty mechanism** before reading successor development scores. Preserve the frozen code, protocol, cache and failures as diagnostics. | Seek independent binder-specific data with prospectively retained design-position contacts and matched inverse-folding baselines. Do not select a favorable subset of the six exposed development families. |
| Novelty claim | None. | No inference about binder success, affinity, or unseen-family generalization. |

## 6 October 2026: positionwise balance and independent source lead

| Status | Statement | Consequence |
|---|---|---|
| Control failure | In the frozen 27-complex cache, just **54/447** positions retain any wrong-pose CA target contact, **27/447** have a descriptive 0.5–2× native contact count, and **0/27** complexes retain contact at every frozen design position. [Full per-complex audit](../results/successor_position_contact_balance_20261006/README.md). | Do not form a favorable post-hoc subset or train V0 to claim pose-conditioned amino-acid utility. |
| Source fact | CAPRI v2022 official metadata queried with three binder/assembly labels yields [ten candidate targets](../02_data/capri_binder_candidate_queue_20261006.json) with 17,159 reported decoys; four are labeled antibody/nanobody interactions, and two pairs share target proteins. Source JSON bytes and SHA256 are pinned in the manifest. | This is a score-blind queue only. Verify actual binder semantics, chain mapping, both-chain family/domain clearance and contact-retaining decoys before any scoring. |
| Coordination fact | The separate external engine branch `research/independent-binder-baselines-20261006` has started a source-gate progress log. The [takeover handoff](LONG_RUNNING_DATA_BASELINE_ENGINE_HANDOFF_20261006.md) now includes full-project continuation if this chat ends. | Keep branches separate and incorporate its evidence without overwriting its work. |
| Novelty claim | **None.** Neither an unscreened queue nor a retrospective contact statistic establishes a new method or working binder. | Design a successor only after independent data and strong matched baselines reveal an exact capability gap that survives the collision audit. |

## 6 October 2026: full Odin method collision and real-source pose diagnostic

| Status | Statement | Consequence |
|---|---|---|
| Prior-art collision | [Odin-Multi full methods](ODIN_MULTISTATE_EXACT_COLLISION_20261006.md) repulsively apply off-target ProteinMPNN amino-acid preferences at predicted binder interface positions and experimentally screen designed binders; AlphaDesign and ResiDPO/ProtAlign further cover multistate and residue-preference design. | Reject broad residue-level target correction, negative interface mask, preference learning and multicontext binder sequence design as novel. The same-target fixed-backbone contact-retaining pose capability remains an unproved empirical question. |
| Protocol | [Prospective decision test](PROSPECTIVE_COUNTERFACTUAL_SEQUENCE_DESIGN_TEST_20261006.md) specifies intervention, score-blind family/pose gates, matched baselines, design outputs and failure outcomes. | No new architecture/training before independently curated data and a baseline gap. |
| Implementation | [Pose-pair checker](POSE_PAIR_INVARIANCE_DIAGNOSTIC_20261006.md) verifies chain identities/backbones, rigid alignments, positionwise CA/heavy contacts and clashes, including multichain targets. Three synthetic regression tests passed. | Use it as a diagnostic only; source/chemistry/affinity validation and prospective thresholds remain separate. |
| Source fact | [CAPRI T050 bounded probe](CAPRI_T050_BOUNDED_SOURCE_PROBE_20261006.md) found direct per-target files and confirmed native A/B antigen plus C binder mapping against RCSB 3R2X. | Enables small source decoy inspection but T050 is not cleared as independent and no wrong pose has passed. |
| Novelty claim | **None.** | Holdout still selection-untouched; all PR #5/#6 negative results remain. |

## 6 October 2026: first independent-source decoy mapping stop

| Status | Statement | Consequence |
|---|---|---|
| Source fact | Official T050 predictor PDB.gz was downloaded and hashed: 27,578,352 bytes, SHA256 `c158b2cf09628c8189f09398366e4f8663cd1797c5efc08d4b629666992f980f`. First model T50_P01.M01 maps A326/B172/C90 versus source native A322/B171/C82. [Exact probe](CAPRI_T050_PREDICTOR_COORDINATE_COMPATIBILITY_20261006.md). | That first submitted model is not directly a fixed-binder/backbone pose-only control; do not score it as such. Other models untested. |
| Transfer limit | An archive-wide length scan was stopped during a slow second transfer and no full-cohort compatibility count was obtained. | Preserve uncertainty, proceed with bounded independent source work rather than extrapolate from one model. |
| Novelty claim | **None.** | Data gate and matched baseline still pending. |
