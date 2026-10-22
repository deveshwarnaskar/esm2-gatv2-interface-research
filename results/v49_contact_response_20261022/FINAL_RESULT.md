# Measured-response result: ESM-2 + GATv2 + frozen V49

Implemented and executed on the user's Windows/WSL PC, in an isolated branch.

## What changed

- V49 predictions, its source-only regime decision and selected transfer family, permitted-target-anchor fit information, and source-cross-fitted reliability enter the internal contact adapter.
- GATv2 projections and evidence pathways train against measured mutation responses.
- Evidence changes contact attention and edge values inside official frozen ESM-2 8M after layer 3. The full arm has no direct evidence-to-task-head shortcut.
- A task-specific mutation-response head consumes final ESM hidden-state changes; native amino-acid logit margins are not assumed to equal experimental response.
- Zero reliability or no contacts gives exact V49 fallback.
- A separately declared, fixed post-fit calibration safeguard uses only the 12 permitted target measurements. It is compared to ordinary V49 calibration on those same measurements.

## Executed scope

27 trained fits: 3 leave-one-partner-out contexts (FOS, JUN, ATF2), 3 arms, 3 seeds. Each fit uses 588 measured source mutation responses from the other two structured contexts, 100 fixed updates, learning rate 0.001. V49 gets all 51 other contexts and the same 12 target calibration measurements. The remaining 282 target mutations are scored after fitting. No winning seed/checkpoint selected.

Source reliability uses three source-context crossfit folds among the 49 background contexts that exclude all three structured contexts. Their anchors are excluded from error estimation. Reliability is a heuristic, not a calibrated probability.

The 3-D inputs are experimental structural templates with previously documented assay-construct mismatches/coverage limits. These three related contexts were examined in earlier development. This is exploratory reused development evidence, not independent family confirmation. Original protected final holdout is not scored.

## Results across all contexts/seeds

Spearman measures mutation ranking (higher better). MAE measures error in this assay's numerical response units (lower better).

| Method | Macro Spearman | Macro MAE | Precision at 10 |
|---|---:|---:|---:|
| Frozen V49 | 0.877989 | 0.407350 | 0.533333 |
| Raw internal ESM-2/GATv2/V49 | 0.716392 | 0.477564 | 0.288889 |
| Raw graph without internal evidence | 0.729782 | 0.484965 | 0.311111 |
| Raw late fusion | 0.736871 | 0.486695 | 0.366667 |
| V49 with ordinary 12-label calibration | 0.877989 | 0.236683 | 0.533333 |
| Internal model with fixed 12-label safeguard | 0.877867 | 0.236639 | 0.533333 |

The neural correction is active: removing internal evidence changes scores by mean absolute 0.004881, shuffling target identities by 0.072777, and edge-feature registration by 0.004892. These changes establish influence, not useful geometry. Shuffling identities improves the raw model's average ranking, so correct target identity is not shown to be beneficial in this trained model.

The calibration safeguard retains at most 3.54% of the internal neural residual in these runs, usually much less. Nearly all calibrated numerical-error improvement comes from ordinary V49 calibration. The internal model does not beat V49's ranking. Do not attribute the ~42% numerical-error reduction to the neural architecture.

## Verification and decision

18 focused tests passed, including actual pretrained ESM-2 forward/backward, nonzero graph/evidence gradients, frozen backbone, no-contact and zero-reliability exact fallback, single-neighbor evidence effect, target-calibration-only inputs, and excluding source anchors from reliability errors.

Decision: **NO SUPERIORITY ESTABLISHED.** The requested joint model is implemented, trainable, tested and executed; a competitive or novel advantage has not been demonstrated. Original raw failures, the fixed calibration audit, all 27 adapter checkpoints, prediction vectors, input provenance, source policies and tests are preserved.

## Reproduce

Install the repository's Torch/fair-esm/NumPy/Biopython/data dependencies and obtain the checksum-pinned public JUN workbook. From repository root, with pretrained ESM-2 cached:

```bash
export PYTHONPATH=src:.:benchmarks/jun_fos_realpose_internal_20261022
python -m pytest -q tests/test_v49_contact_response.py tests/test_evidence_conditioned_adapter.py
python scripts/run_v49_contact_response.py --repo . --workbook /path/to/jun_data3.xlsx
python scripts/summarize_v49_contact_response.py
python scripts/calibrate_v49_contact_response.py --workbook /path/to/jun_data3.xlsx
```

Prepared evidence caches are bound to the workbook and experiment configuration hashes. Keep the raw and calibrated reports separate. No protected final holdout is needed to reproduce this experiment.
