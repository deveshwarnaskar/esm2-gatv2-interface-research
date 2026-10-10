# V19 direct target-coupling gate — target-independent control evaluation fix — 2026-10-10

**Status: implementation correction to enforce the already-frozen metric convention. Scientific thresholds unchanged.**

The correction freeze explicitly declared that Arm A is exactly target-independent and therefore has no target-ranking information; its target-profile Spearman must be assigned `0.0` because a constant profile has undefined rank correlation.

A first completed run revealed that floating-point jitter across numerically identical repeated target rows produced a tiny nonzero Arm-A macro Spearman (`0.002742...`) instead of the frozen exact-zero convention. This cannot affect the decisive C-vs-B tolerance check, which had already failed, and it does not alter model fitting.

The evaluator now sets Arm-A target-profile Spearman to exactly `0.0` after prediction, as preregistered. The full deterministic run is repeated only to generate a protocol-conformant result artifact; C/B/D outputs are expected to reproduce up to deterministic floating-point behavior. No thresholds, seeds, epochs, data, model parameters, or losses are changed.
