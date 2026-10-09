# V19-SR2 candidate-conditioned energy gate freeze — 2026-10-09

**Status: FROZEN BEFORE SR2 DEVELOPMENT SCORES. Novelty claim: NONE. V8 confirmation and original final holdout remain SEALED.**

V19-SR failed the frozen development gate (`0.64536` macro log loss versus V8-B `0.49196`). The failure-motivated diagnosis is specific: V19-SR formed one shared nonlinear hidden state before a linear 20-AA projection, while V8-B places mutant identity inside its nonlinear scorer. This gate tests exactly one successor that fixes that representational bottleneck without changing the data, loss, training budget, split, or primary metric.

## Frozen SR2 architecture

Use the same compact context as V19-SR: global protein, local site/window, WT one-hot, and position. Mutant identity is not an encoder input; it only selects the candidate amino-acid energy after all 20 energies have been evaluated.

For partner `T` and amino acid candidate `a`:

`h_a(T) = ReLU(Wc c + Wt T + e_a + b)`

`E(a|T) = v^T h_a(T) + d`

where `e_a` is a learned amino-acid embedding in the same 32-dimensional hidden space. Evaluate this shared energy function for all 20 amino acids and normalize with `log_softmax(E)`.

The mutation contribution and pair score remain exactly:

`delta(T) = log P(mut|T) - log P(WT|T)`

`S_SR2 = delta(T1) - delta(T0)`.

Hidden width is fixed at 32. The parameter count is exactly 42,337: identical to frozen V8-B. The candidate-AA embedding enters **before** the nonlinearity, allowing amino-acid identity to modulate hidden activation while retaining one normalized 20-AA distribution usable for design.

This amino-acid-conditioned energy parameterization is generic machinery and is not itself a novelty claim. The only possible future novelty remains the narrower sign-reversal-identifiable normalized design construction.

## Frozen training and comparison

Reuse the exact V8 train/development split, frozen ESM-2 embeddings, seeds `7,17,27`, AdamW, learning rate `1e-3`, weight decay `1e-3`, maximum 500 epochs, patience 60, and development early stopping by equal-connected-component macro binary log loss.

Reproduce V8-B again in the same run. Confirmation is not scored.

## Sanity controls

Before fitting, require:

1. 20-AA normalization error < `1e-6`;
2. partner scalar-logit shift invariance < `1e-6`;
3. identical AA-specific energy-vector addition to both partners leaves the cross-partner mutation score unchanged < `1e-6`;
4. partner swap negates the score < `1e-6`;
5. SR2 and V8-B trainable parameter counts are exactly equal.

## Frozen decision

SR2 advances only if seed-averaged `SR2 - B` development macro log loss is negative **and** the paired connected-component bootstrap 95% interval is entirely below zero (10,000 resamples, seed `20261008`).

If SR2 fails, stop this sequence-only architecture search rather than introducing another post-hoc head on the same development partition. If SR2 passes, freeze a separate confirmation protocol before scoring the sealed V8 confirmation set.
