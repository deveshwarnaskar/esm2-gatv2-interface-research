# Adaptive sequence-plus-fold successor: negative exploratory result

Source: [run 36736878797](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36736878797), code checkpoint `2c7226c629f34d5b545e44c699c47a7525390909`. The hosted job passed the software suite, regenerated the exact train-derived 228/64 manifest (SHA256 `1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`), fit three five-epoch seeds, and completed all paired family comparisons. The separate branch verification run [36736878654](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36736878654) passed **74 tests, 3 optional skips**. ESM-2 8M remained frozen. The original 58 validation and 58 final holdout were not scored.

The new `fold_sequence_101` arm combines pooled target-sequence ESM states and binder intrachain GATv2, with no cross-pose branch. It has **229,575 trainable parameters**, 68 more than joint; seeds 7/17/27 use the same 5 epochs, mask seed, training budget and evaluator as the archived 24-arm study. This is adaptive exploration on the **same** 35 development components, not independent confirmation.

| Seed | Family-macro development NLL | Paired delta vs ESM-2 | Best epoch |
|---:|---:|---:|---:|
| 7 | 2.892900 | −0.031030 | 3 |
| 17 | 2.890759 | −0.033170 | 5 |
| 27 | 2.898530 | −0.025400 | 5 |
| Three-seed mean | **2.894063** | **−0.029867** | — |

The family-bootstrap 95% interval versus ESM-2 is **[−0.064706, 0.005195]**. Fourteen of 35 families have a positive NLL delta; worst family harm is +0.223285. Seed NLL standard deviation is 0.004014. The full `fold_sequence_summary.json` contains per-family deltas, seed values and intervals, numerical-provenance checks, and all direct comparisons.

| New arm minus archived control | Mean NLL delta | Family-bootstrap 95% CI |
|---|---:|---:|
| intra-only width 64 | +0.003938 | [−0.005764, 0.013986] |
| intra-wide width 175 | +0.001189 | [−0.005717, 0.008363] |
| joint width 64 | +0.003616 | [−0.004994, 0.012258] |
| sequence-wide width 239 | +0.002640 | [−0.011022, 0.016987] |

Positive point estimates favor every listed control; every direct interval includes zero. No incremental target-sequence benefit atop binder fold is demonstrated. The fixed training probe averaged NLL 2.577419 and a delta of −0.083447 versus ESM-2, compared with −0.029867 on development. That training/development divergence gives no evidence that a larger model is the scientific bottleneck. It does not prove the exact cause of generalization loss.

**Decision:** retain the smaller intra-only arm as the most economical exploratory reconstruction control, not as a confirmed geometric or binder designer. Stop selecting new architectures on this reused development split. A future test of intrachain geometric utility needs a frozen graph-blind or rewired-graph control and independent family-separated data; target pose needs independently supplied physically matched alternative poses. None of these results demonstrates binding, selectivity, physical pose utility, or original architecture. The original validation/final holdout remain untouched; PR #5 and all failed V1–V4 pose audits remain preserved.

`runs/fold_sequence_101/seed_{7,17,27}/result.json` preserves complete histories, per-example and per-seed outcomes. `run_index.json` records SHA256 checksums, artifact provenance, and the untouched holdout flag. Checkpoints and diagnostic graphs remain in the hosted workflow artifact for its retention period; the code, frozen source manifest and complete numerical results are committed here for rerun.
