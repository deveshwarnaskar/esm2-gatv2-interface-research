# V18 odd swap-set residual — production implementation gate — 2026-10-09

**Status: IMPLEMENTATION_GATE_PASS. Empirical benefit: UNTESTED. Novelty claim: NONE. Protected validation/final holdout remain SEALED.**

`src/interface_esm/odd_swap_set_residual.py` implements the V18 candidate as an ordinary GATv2 target-to-binder path plus a separately gated counterfactual pair-token path.

For each receiver, the candidate builds a complete target-feature x geometry pair tensor, forms every vector swap contrast `D[j,k] = U[j,j] + U[k,k] - U[j,k] - U[k,j]`, applies a shared bias-free linear map followed by `tanh` to each contrast token, and only then mean-pools the encoded tokens. The zero-start swap gate injects that pooled vector through a dedicated output projection.

The primary matched control is `mode='linear_control'`. It has exactly the same trainable tensors and execution order except that it omits the pre-pooling `tanh`, so its second path remains a linear transform of the V17-collapsed statistic. This gives an exact-capacity test of whether preserving pair-resolved nonlinear interaction information matters.

The implementation retains exact ordinary-GATv2 fallback when the swap gate is zero. One-edge neighbourhoods keep the base path and have a zero swap path. The contrast encoder has no bias, preserving the odd sign relation for the two-edge target-row swap.

Focused production tests: **10 passed**. Complete repository suite: **186 passed, 3 skipped**. Tests cover exact GATv2 fallback, parameter identity of candidate/control, zero-start identity, additive-null cancellation, two-edge antisymmetry, one-edge behavior, edge-reordering invariance, a same-linear-summary/different-nonlinear-output witness, first-step gradients for both gates, and bias-free odd encoding.

This gate establishes software and algebraic consistency only. It does not establish reconstruction benefit, interaction utility, unseen-family generalization, physical validity, or historical novelty.
