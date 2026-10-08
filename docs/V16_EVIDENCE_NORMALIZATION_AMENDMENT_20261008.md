# V16 evidence normalization — pre-fit amendment — 2026-10-08

**Status: PRE-FIT MATHEMATICAL AMENDMENT. No model outcome has been observed. Novelty claim: NONE. Protected data remain sealed.**

The initial V16 algebraic checkpoint normalized assignment evidence as

`z = e / sqrt(mean(C^2) + eps)`.

An exact two-edge analysis exposed an undesirable scale collapse before any V16 fitting. For every nonzero two-edge centered table

`C = [[d,-d],[-d,d]]`,

we have `e=d` and `sqrt(mean(C^2))=|d|`. Ignoring the numerical epsilon, the normalized evidence is therefore simply `sign(d)`, so `rho=tanh(z)` has nearly the same magnitude `tanh(1)` for an arbitrarily weak or strong nonzero interaction.

That behavior preserves sign but discards interaction magnitude and can overreact to tiny numerical interactions. It is not the intended inductive bias.

## Amended normalization

Before any fitted outcome, freeze instead

`rho = tanh(e / (1 + sqrt(mean(C^2))))`.

The constant `1` is fixed and nontrainable. This retains all V16 nulls while preserving magnitude near zero:

- `C=0` gives `rho=0` exactly;
- for small interactions, `rho` is approximately `e`;
- for the two-edge case, `rho=tanh(d/(1+|d|))`, which is monotone in interaction magnitude and flips sign under the swap;
- for large interactions the denominator prevents unbounded score-scale amplification and the outer `tanh` remains bounded.

No seed, dataset, threshold, optimizer or model outcome motivated this change. The only input was the symbolic two-edge form already used to reject V15. The previous formula remains preserved in Git history and must not be reported as a fitted V16 result.
