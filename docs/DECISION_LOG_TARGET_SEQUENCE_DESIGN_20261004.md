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
