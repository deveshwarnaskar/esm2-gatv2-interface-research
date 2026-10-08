# V12 nested optimization smoke result — 2026-10-08

**Status: `DO_NOT_ESCALATE_UNDER_FROZEN_RULE`. V12 empirical promotion: FAILED. Architecture originality claim: NONE. Original validation/final holdout: SEALED.**

This executes the frozen protocol in `V12_NESTED_OPTIMIZATION_SMOKE_FREEZE_20261008.md` with the derivative-only amendment recorded before any outcome in `V12_NESTED_OPTIMIZATION_SMOKE_AMENDMENT_20261008.md`.

The test used only the nested 154/74 split derived from the previously train-derived training pool. It did not contain the old 64 development examples, the PR #5 validation split, or the original final holdout.

## Matched budget

- ordinary one-pass GATv2 adapter: **84,033** trainable parameters;
- V12 registration-centered adapter: **83,937**;
- V12 minus standard: **-96** parameters.

The frozen ESM-2 8M baseline family-macro NLL on the smoke-development set was **2.7799620793**.

## Reconstruction result

After exactly one frozen training epoch:

- standard adapter actual-registration NLL: **2.7799630149**;
- V12 actual-registration NLL: **2.7799609300**;
- V12 minus standard: **-0.0000020850**.

Thus V12 satisfies the first escalation condition (`<= +0.02`) by being essentially tied with the ordinary adapter on this tiny reconstruction smoke.

Neither trained arm demonstrated a meaningful improvement versus the frozen ESM baseline:

- standard minus frozen ESM: **+0.0000009357**, family-bootstrap 95% CI **[-0.0000783029, +0.0000913247]**;
- V12 minus frozen ESM: **-0.0000011493**, family-bootstrap 95% CI **[-0.0000028095, +0.0000004654]**.

These differences are numerically tiny and this endpoint is only native masked-residue reconstruction.

## Registration-control result

The predeclared mechanism readout was the NLL penalty caused by rotating target-source identities across the same geometry slots within each binder neighbourhood.

- standard registration utility: **0.0000003871**, CI **[-0.0000023083, +0.0000017692]**;
- V12 registration utility: **0.0000008450**, CI **[-0.0000038549, +0.0000019802]**;
- V12 minus standard registration utility: **+0.0000004580**.

The frozen second escalation threshold required at least **+0.005**. The observed value is roughly four orders of magnitude smaller and the within-arm intervals include zero.

Therefore the predeclared escalation rule is **FALSE**.

## Training diagnostics

The standard adapter gate after one epoch was **0.00306491**. The V12 gate was **0.01151954**, so the V12 scalar gate did move away from zero.

One V12 training sample, containing one masked residue, had no trainable V12 dependency because its relevant neighbourhood had no feature-to-geometry reassignment degree of freedom. Its zero derivative was handled exactly as documented in the pre-outcome amendment. The standard arm had no such structurally zero-gradient sample.

The learned nonzero V12 gate together with the near-zero registration utility shows that this is not simply an initialization failure. Under this frozen one-epoch recipe the branch can receive gradients, but it did not produce the predeclared amount of registration-sensitive development behavior.

## Decision

**Do not escalate V12 to a larger multi-seed development comparison under this learning recipe.** Do not tune the width, threshold, seed, mask rule or registration transform after seeing this result to make V12 pass.

This negative empirical result does **not** retroactively prove the architecture composition historically non-original. The bounded prior-art audit and the empirical usefulness question remain separate. It does mean V12 is not currently supported as the paper's leading architecture on the project's own frozen cheap mechanism screen.

The production implementation, mathematical-null tests and this negative smoke result remain useful durable evidence. Any later revisit of the same architecture would require a separately motivated and predeclared scientific reason rather than post-hoc rescue.

## What remains protected

- PR #5 and PR #6 are unchanged;
- all V5-V11 negative checkpoints remain preserved;
- the original validation set was not scored;
- the original final holdout remains sealed;
- V8 confirmation remains unopened;
- no RFdiffusion or codon detour was started.
