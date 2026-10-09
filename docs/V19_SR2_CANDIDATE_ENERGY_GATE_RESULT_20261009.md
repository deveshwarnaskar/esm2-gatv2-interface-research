# V19-SR2 candidate-conditioned energy gate result — 2026-10-09

**Status: `V19_SR2_DEV_FAIL_CONFIRMATION_NOT_EVALUATED`. Novelty claim: NONE. V8 confirmation and original final holdout remain SEALED.**

SR2 was the single failure-motivated successor predeclared after V19-SR. It restored amino-acid identity inside the nonlinear energy function while retaining a normalized 20-AA distribution and exactly matching the frozen V8-B parameter count (42,337 trainable parameters each).

The frozen V8-B baseline again reproduced exactly: historical and reproduced seed-mean development macro log loss were both `0.491960393000422`.

SR2 seed-mean development macro log loss was `0.6644971413551181`. Thus `SR2 - B = +0.17253674835469607`, where lower is better. The paired connected-component bootstrap estimate was `+0.172536748354696` with 95% interval `[-0.10255676479976038, +0.415388979427107]` over 10,000 deterministic resamples.

The frozen advancement rule required a negative mean difference and a bootstrap interval entirely below zero. Neither passed. SR2 is rejected, and the sealed confirmation partition was not evaluated.

This also weakens the simple explanation that V19-SR failed only because amino-acid identity entered after the nonlinearity. SR2 put a learned candidate-AA embedding before the nonlinearity with exact parameter matching, yet remained substantially worse than the scalar independent-partner baseline.

Per the prospective freeze, **stop this sequence-only architecture search on the V8 development partition**. Do not create SR3 by changing width, activation, depth, loss, or regularization on the same development set. The positive scientific result remains that partner-specific mutation information is learnable (V8-B), while two normalized 20-AA design parameterizations failed to retain that capability under family-separated development.

Any future architecture attempt must first introduce a genuinely new evidence source/endpoint, not another head tuned against this development partition.

Raw result: `results/v19_sr2_candidate_energy_gate_20261009/evaluation.json`.
