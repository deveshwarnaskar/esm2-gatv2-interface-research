# V12 production block implementation gate — 2026-10-08

**Status: `IMPLEMENTATION_GATE_PASS`. Empirical benefit: UNTESTED. Novelty claim: NONE. Original final holdout: SEALED. PR #5/#6 and all negative checkpoints remain untouched.**

This checkpoint turns the registration-centered V12 architecture survivor into a production-form repository block without changing the scientific claim. The generic mathematics — permutation/group averaging, two-way centering, functional-ANOVA interaction purification and bilinear/covariance interaction terms — remain established prior art. The only surviving research claim is the narrower protein-sequence-design composition documented in the V12 architecture audit.

## Implemented block

`src/interface_esm/registration_interaction.py` adds `RegistrationInteractionAdapter`.

For each receiving binder residue with `M` incoming interface edges, the block:

1. keeps the observed target-hidden-state multiset and geometry-slot multiset fixed;
2. forms the full `M x M` shared-weight target-feature x geometry-slot pair-message matrix;
3. double-centers that matrix to remove every constant, target-only and geometry-only main effect from the residual branch;
4. pools only the observed target-feature/geometry registration along the diagonal;
5. applies a scalar zero-start residual gate; and
6. returns the same adapter API expected by `InterfaceESM`.

The implementation is `O(M^2)`, not `O(M!)`. `observed_minus_permutation_mean()` and the tests verify that the double-centered observed diagonal is exactly equal to the observed registration minus the mean over the complete permutation orbit.

Neighbourhoods with fewer than two incoming geometry slots return exactly zero registration signal because no feature-to-geometry reassignment degree of freedom exists.

## Focused invariants

`tests/test_registration_interaction.py` covers eight architecture contracts:

- additive target-only + geometry-only + constant pair functions are annihilated by double centering;
- the `O(M^2)` contrast equals an explicit complete permutation-orbit calculation;
- the zero-start gate is an exact identity;
- opening the gate yields a registration-sensitive signal;
- joint input-edge reordering does not change the result;
- empty and one-edge neighbourhoods have exactly zero signal;
- the scalar gate receives a first-step gradient while the forward path remains exactly at the frozen base at initialization; and
- the adapter plugs into the existing `InterfaceESM` wrapper without changing the frozen backbone API, including exact recovery of base logits at zero start.

Focused result:

`8 passed in 1.35s`

## Repository regression result

The new worktree initially lacked optional test dependencies (`biopython`, `requests`, `psutil`), which caused collection errors unrelated to the V12 code. After installing the repository's declared test extras into the isolated worktree environment, the full repository suite completed:

`151 passed, 3 skipped in 5.04s`

No protected validation or final-holdout examples were scored to obtain these results. These are software/invariant tests only.

## Scientific interpretation

This checkpoint establishes that the V12 composition can be implemented in the existing codebase while preserving the exact mathematical nulls and zero-start frozen-ESM identity contract. It does **not** establish that V12 improves prediction, generalizes to unseen families, or is globally first/unique.

The key falsifiable restriction remains: if target identity/features and interface geometry contribute only through their separate marginals, the V12 residual branch must be zero. The branch can activate only through their registration-sensitive interaction under the shared pair function.

## Next gate

Freeze one small development-only comparison before fitting anything large. The comparison must use the same frozen base model and matched trainable capacity, and it must include the ordinary one-pass interface adapter as the closest implementation baseline. The original final holdout remains sealed.

Because the earlier experimentally paired structure gate failed, any development source used next must be labeled correctly: existing geometry-development data may test the architectural mechanism, but it cannot by itself establish independent-family experimental target-switch validation. Do not replace missing experimental complexes with modeled structures and describe them as experimental evidence.
