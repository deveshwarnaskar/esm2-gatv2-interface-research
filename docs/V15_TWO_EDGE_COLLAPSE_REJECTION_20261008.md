# V15 two-edge collapse — rejection before fit — 2026-10-08

**Status: REJECT_V15_BEFORE_FIT. Novelty claim: NONE. The frozen V15 smoke protocol remains unexecuted. Original validation/final holdout and V8 confirmation remain SEALED. All V12-V14 negatives remain binding.**

## Exact collapse

V15 double-centers each local target-feature x geometry compatibility matrix `S` and then applies a softmax to the observed diagonal of the centered matrix.

For every 2 x 2 score matrix, exact row/column centering has the form

`C = [[d, -d], [-d, d]]`.

Therefore the observed diagonal entries are always equal:

`C[0,0] = C[1,1] = d`.

The V15 routing distribution is consequently

`softmax([d,d]) = [1/2, 1/2]`

for **every two-edge neighbourhood**, irrespective of the interaction strength or which target feature occupies which geometry slot. The architecture is thus provably unable to use registration information to choose between two incoming target messages in this common local case.

## The interaction signal itself was not absent

The collapse belongs to the V15 readout, not to two-way centering itself. The scalar observed-assignment contrast

`e = mean(diag(C))`

can be nonzero. Under the only nontrivial two-row reassignment, the same scalar changes sign. Thus the local interaction information is still present in the centered matrix; the diagonal softmax discards it because both observed routing logits are identical.

`scripts/research_audit/verify_v15_two_edge_collapse.py` verifies this identity on 20 random 2 x 2 matrices. Frozen numerical result:

- maximum centered-diagonal gap: `1.6653345369377348e-16`;
- maximum assignment sign-flip error: `1.1102230246251565e-16`.

Both are numerical zero.

## Decision

Reject V15 as the project's leading architecture **before fitting it**. Do not execute the already-frozen smoke merely to obtain an outcome for an architecture with this exact representational blind spot. The frozen protocol and implementation remain preserved as evidence that the rejection occurred after specification but before outcome observation.

This avoids a post-hoc rescue: no width, seed, optimizer, split, threshold or centering rule is changed after a model result, because no V15 model result was produced.

## Constraint for the successor

The successor must retain all three desirable V15 properties:

1. preserve the ordinary target/geometry value path rather than zeroing useful content;
2. reduce exactly to the ordinary raw adapter when no registration interaction exists; and
3. remain parameter-identical to its raw baseline where possible.

But it must **not** use the centered observed diagonal as independent per-edge softmax logits. A safer next direction is to summarize the centered matrix into a neighbourhood-level assignment-evidence scalar and let that evidence modulate an otherwise ordinary raw attention distribution. Such a route must receive its own algebraic collapse check and prior-art audit before implementation.
