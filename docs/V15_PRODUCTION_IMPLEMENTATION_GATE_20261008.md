# V15 interaction-purified attention — production implementation gate — 2026-10-08

**Status: IMPLEMENTATION_GATE_PASS. Empirical benefit: UNTESTED. Novelty claim: NONE. Original validation/final holdout remain SEALED. All earlier negative checkpoints remain preserved.**

## Production block

`src/interface_esm/interaction_purified_attention.py` adds `InteractionPurifiedAttentionAdapter` with two parameter-identical modes:

- `raw`: exact ordinary single-head GATv2 compatibility on the observed target-feature/geometry edge pairs;
- `interaction_centered`: constructs the complete local target-feature x geometry-slot compatibility matrix, removes row and column main effects, then uses only the observed diagonal for the incoming-edge softmax.

Both modes retain the identical ordinary target/geometry value path and zero-start residual gate.

For a receiver with `M` incoming edges, the centered route costs `O(M^2)` score evaluations. One-edge neighborhoods are not structurally dead: their centered routing score is zero, their softmax weight is exactly one, and the ordinary value still passes.

## Attribution contract

The new raw mode was loaded directly from the existing `CrossInterfaceAdapter(..., attention="gatv2")` state dict and matches its forward result to numerical precision. The raw and centered modes have the same trainable parameter names and counts. This lets the next smoke isolate the routing rule instead of confounding it with capacity or value-path changes.

## Focused invariants

`tests/test_interaction_purified_attention.py` verifies:

1. additive target-only plus geometry-only compatibility matrices are annihilated for routing;
2. raw mode exactly reproduces the existing GATv2 adapter under shared weights;
3. raw and centered modes are parameter-identical;
4. zero-start is an exact identity;
5. a genuine interaction witness changes centered versus raw routing/output;
6. joint input-edge reordering leaves the result unchanged;
7. one-edge neighborhoods still transmit the ordinary value; and
8. the scalar gate receives a first-step gradient.

Focused result: **8 passed in 0.29 s**.

Complete repository result after adding V15: **168 passed, 3 skipped in 6.45 s**.

## Scientific interpretation

This gate establishes only that V15 is a coherent, tractable routing constraint compatible with the existing CIGAT/ESM-2 wrapper. It does not establish useful target dependence, sequence-design improvement, historical priority, measured interaction benefit, or unseen-family transfer.

Generic double-centered attention is explicitly prior art, including US20240362420A1. GATv2, target-aware design, geometry-conditioned interactions and ANOVA centering are excluded from any novelty claim. The only surviving composition hypothesis is the protein-design-specific use of a locally purified target-feature x geometry compatibility matrix **only for routing**, while the value/content channel remains ordinary.

## Next gate

Freeze one tiny train-derived smoke before fitting. Compare `interaction_centered` against the parameter-identical `raw` mode, using identical frozen ESM-2 weights, masks, optimizer settings and family-separated development material. Use a fresh train-derived split and do not touch original validation/final holdout or V8 confirmation.
