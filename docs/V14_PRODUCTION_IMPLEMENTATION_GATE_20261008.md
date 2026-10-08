# V14 production implementation gate — 2026-10-08

**Status: IMPLEMENTATION_GATE_PASS. Empirical benefit: UNTESTED. Novelty claim: NONE. Original final holdout: SEALED. V12/V13 negative decisions remain binding.**

V14 is now implemented as `TriadicRegistrationLogitAdapter` plus `TriadicLogitESM` in `src/interface_esm/triadic_logits.py`.

The implementation keeps the frozen ESM-2 base path intact. For each binder position with at least two incoming interface slots it builds a shared candidate-AA x target-feature x geometry-slot score tensor, exactly centers all three axes, pools only the observed feature-to-geometry registration, and adds the resulting 20-way zero-sum residual directly to the canonical amino-acid logits. The scalar residual gate starts at zero.

The production block preserves the intended V14 contracts:

- every constant, one-way, and two-way score component is removed by exact three-axis centering;
- a genuine candidate-AA x target-feature x geometry interaction can survive;
- reassigning target features across fixed geometry slots can change the V14 residual;
- jointly reordering observed edges cannot change the result;
- neighbourhoods with fewer than two slots have exactly zero registration signal;
- V14 residual logits sum to zero across the 20 canonical amino acids;
- zero-start reproduces the frozen ESM logits exactly;
- the zero-start gate receives a first-step gradient;
- only canonical amino-acid logits are modified after the gate opens.

Focused production tests: `7 passed in 1.07s`.

Full repository regression after adding V14: `160 passed, 3 skipped in 3.68s`.

For ESM-2 8M with edge width 16 and V14 hidden width 86, the V14 adapter has 84,023 trainable parameters. The ordinary GATv2 `CrossInterfaceAdapter` at hidden width 64 has 84,033, a difference of only -10 parameters. This gives a nearly exact matched-capacity comparison for the next smoke.

No biological labels, original validation examples, V8 confirmation, or final-holdout examples were used for this implementation gate.

## Next gate

Freeze one small development-only mechanism smoke before fitting. Compare:

1. frozen ESM-2 baseline;
2. ordinary one-pass GATv2 adapter;
3. V14 direct triadic-logit adapter.

Use identical masks, data, optimization budget, and registration-roll control. V14 must show a nontrivial registration-sensitive effect without a material reconstruction penalty before any larger experiment. The smoke is not novelty evidence and must not be presented as independent biological confirmation.
