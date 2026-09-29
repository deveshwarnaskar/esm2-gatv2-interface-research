# Stage C: completed frozen diagnosis

Executed by [GitHub Actions run 36583500981](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36583500981) on the committed manifest content SHA256 `446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`. The workflow verified the decompressed manifest and both A/B archive checksums before restoring the exact protocol. It then ran all 18 Stage C replications (three seeds for each of cross/intra/both × CA/frames), saved every result and best/last checkpoint in the split compressed tar, and committed `decision.json`, `validation_summary.json`, `run_index.json`, the protocol, console log and suite log. `summary.json` records archive-part and full-archive hashes. The complete run index contains 31 unique A/B/C fits (8 A, 5 additional B, 18 C).

| Scope | Geometry | Family-macro validation NLL | Paired delta NLL vs ESM-2 | Family bootstrap 95% CI | Gate |
|---|---|---:|---:|---|---|
| cross | CA | 2.71994 | −0.00761 | [−0.03138, 0.01639] | fail |
| cross | frames | 2.71898 | −0.00857 | [−0.03437, 0.01810] | fail |
| intra | CA | 2.72050 | −0.00705 | [−0.04383, 0.02616] | fail |
| intra | frames | 2.71938 | −0.00817 | [−0.04619, 0.02573] | fail |
| both | CA | 2.71880 | −0.00876 | [−0.04722, 0.02913] | fail |
| both | frames | 2.71606 | −0.01149 | [−0.04663, 0.02267] | fail |

Negative delta favors the adapter, but every interval includes zero. Independently inspecting all 18 run-index entries shows every seed's family-bootstrap upper bound is above zero. Thus no cross/both group satisfies the predeclared requirement that all three replicates have negative deltas and negative upper bounds. `decision.json` correctly sets `validation_gate_passed=false`, `selected_candidate=null`, `holdout_evaluated=false`, and `counterfactual_implemented=false`. This is a negative target-interface validation result, not evidence that the architecture is useful.

The hosted suite reports 53 passed and three optional integrations skipped; the previous cohort archive retains the separate 56-pass integration-enabled run. The Stage C fit itself loaded the official pretrained ESM-2 8M weights. Do not relabel skipped optional tests as passed in this execution.

Do not score the reserved final holdout to select a replacement. A new architecture is an exploratory successor with new predeclared validation controls and an exact-mechanism prior-art comparison. The present PR remains a draft diagnosis checkpoint.
