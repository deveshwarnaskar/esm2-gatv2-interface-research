# V16 registration-evidence gated residual — production implementation gate — 2026-10-08

**Status: IMPLEMENTATION_GATE_PASS. Empirical biological benefit: UNTESTED. Novelty claim: NONE. Original validation/final holdout and V8 confirmation remain SEALED. All V12-V15 negative/rejection checkpoints remain preserved.**

## Production block

`src/interface_esm/registration_evidence_gate.py` implements `RegistrationEvidenceGatedAdapter`.

The adapter preserves the existing single-head GATv2 compatibility, softmax routing, target/geometry value path and output projection. It adds only a second scalar zero-start gate and the deterministic registration-evidence calculation from the already-computed local compatibility matrix.

For each receiving binder residue:

1. construct the ordinary local GATv2 compatibility matrix over every target-feature x geometry-slot pairing;
2. use the observed diagonal for the **ordinary** GATv2 softmax/message;
3. double-center the same matrix;
4. compute normalized observed-assignment evidence `rho = tanh(mean(diag(C)) / (1 + sqrt(mean(C^2))))`;
5. update with `tanh(base_gate)*delta + tanh(evidence_gate)*rho*delta`.

The ordinary path is therefore never replaced by the counterfactual statistic. Setting the evidence gate to zero exactly recovers the existing GATv2 adapter under copied weights.

## Parameter-identical attribution control

Mode `constant` uses the same network, parameters and two scalar gates but replaces `rho` by constant `1`. Mode `evidence` uses the sample-specific registration statistic.

For ESM-2 8M width 320, CA edge width 16 and hidden width 64:

- existing one-gate GATv2 adapter: **84,033** trainable parameters;
- V16 evidence mode: **84,034**;
- V16 constant-control mode: **84,034**.

The one-parameter increase is the second scalar gate. The primary V16-vs-control attribution comparison is exactly parameter matched.

## Focused invariants

`tests/test_registration_evidence_gate.py` verifies eight production contracts:

- zero evidence gate recovers the existing GATv2 forward result under copied weights;
- evidence and constant modes have identical parameter names/counts;
- both zero-start gates recover the input state exactly;
- one-edge neighbourhoods have zero registration evidence but retain the ordinary target message;
- the exact two-edge interaction discarded by V15 survives and changes sign under the target-row swap;
- opening the evidence path changes the candidate relative to the constant control on an interaction witness;
- joint edge reordering is invariant; and
- both base and evidence gates receive nonzero first-step gradients on a two-edge interaction witness.

Focused result: **8 passed in 0.25 s**.

Complete repository result after V16: **176 passed, 3 skipped in 5.26 s**.

## Why this is a stronger engineering candidate than V12-V15

V12 and V14 could only express target dependence through a purified branch and empirically became nearly insensitive to registration. V15 preserved the value path but made purified diagonal scores responsible for routing, which is mathematically blind for every two-edge neighbourhood. V16 retains a fully ordinary base path and makes the registration statistic an optional, separately gated modulation. The candidate can therefore fall back exactly to the ordinary adapter instead of paying a mandatory representational cost.

This is an engineering advantage, not a novelty or performance result.

## Prior-art limit

Residual gating, dynamic/context gating, GATv2, interaction centering and counterfactual evidence modulation are all established ideas. AgForce supplies a close protein-design collision for target-forcing via gated bottlenecks/cross-attention. GAUGE supplies a generic close collision for counterfactual evidence mapped into gates/attention bias. Dynamic-temperature and context-conditioned attention are also well established, including protein models.

The only unresolved composition-level question is whether the exact matched-registration statistic used as a separate gain on an otherwise intact target-to-binder sequence-design residual has been published. The bounded search has not established worldwide absence.

## Next decision gate

The next useful evidence would be a predeclared, train-derived comparison of evidence mode versus the parameter-identical constant control and the ordinary one-gate GATv2 reference. Because model-fitting execution is a separate empirical step, this implementation checkpoint does not reinterpret software tests as model performance.
