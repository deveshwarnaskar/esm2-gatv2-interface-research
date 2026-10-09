# V19-SR development capability gate result — 2026-10-09

**Status: `V19_SR_DEV_FAIL_CONFIRMATION_NOT_EVALUATED`. Novelty claim: NONE. V8 confirmation and original final holdout remain SEALED.**

The frozen gate compared the normalized 20-AA V19-SR residual directly with the frozen V8 independent-partner scorer on exactly the same train/development split, frozen ESM-2 8M embeddings, seeds, optimizer, early-stopping rule, and component-macro primary metric.

The baseline reproduced exactly: V8-B historical seed-mean development macro log loss `0.491960393000422`; reproduced value `0.491960393000422`; absolute reproduction error `0.0`.

V19-SR seed-mean development macro log loss was `0.6453583242559144`. Therefore `D - B = +0.15339793125549245`, where lower is better. The paired connected-component bootstrap estimate was `+0.15339793125549248` with 95% interval `[-0.11772927636312823, +0.4272623052601257]` over 10,000 deterministic resamples.

The frozen rule required both a negative seed-mean difference and a bootstrap interval entirely below zero. Neither condition passed. V19-SR is therefore rejected under this sequence-only capability gate, and the sealed V8 confirmation partition was not evaluated.

The failure is informative rather than a numerical near miss. The constrained 20-AA distribution retained some partner signal (its loss is below chance-level ~0.693), but it discarded a large fraction of the capability captured by the scalar independent-partner baseline. A likely mechanistic interpretation is that the simple shared-hidden/linear-20-AA readout is too restrictive for heterogeneous mutation transitions: V8-B receives the mutant identity inside its nonlinear scorer, whereas V19-SR only uses mutant identity to select one coordinate after a shared hidden state is formed.

This interpretation does **not** authorize tuning this same gate. Width, epochs, losses, split, seeds, or thresholds must not be changed post hoc and called the same experiment. Any successor must be separately versioned and must address this specific representational bottleneck rather than return to registration-pooling search.

Raw result: `results/v19_sr_dev_gate_20261009/evaluation.json`.
