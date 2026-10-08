# V14 local-swap registration evidence — nested optimization smoke freeze — 2026-10-08

**Status: FROZEN BEFORE OUTCOMES. Novelty claim: NONE. This is an engineering/mechanism escalation screen, not independent confirmation. Original validation/final holdout and V8 confirmation: NOT IN INPUT.**

V14 has passed its algebraic and production-wiring gates. This protocol asks whether the local matched-registration operator can optimize at all and whether it creates more sensitivity to the correct target-feature/geometry assignment than a parameter-identical scorer that sees only the observed assignment.

A pass authorizes only a separately frozen multi-seed development comparison. A fail blocks immediate escalation under this learning recipe. Historical originality is a separate question.

## Frozen data boundary

Use only the deterministic nested train-derived manifest already used for the V12 engineering screen:

- parent diagnosis manifest: `446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`;
- first train-derived 228/64 manifest: `1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`;
- nested V14 smoke manifest: `3196a8ba4f1080f3a86864770ada63a0c8b373014c434e235bbff42cc7e868a9`;
- nested training records: **154**;
- nested smoke-development records: **74**;
- connected components before nested assignment: **68**.

The nested manifest is regenerated deterministically using `interface_esm.data.development`: seed `20260929`, fraction `0.2` for the 228/64 train-derived split, then seed `20261008`, fraction `0.2` on only those 228 training records. The resulting hashes must match exactly before fitting.

The old 64 train-derived development records, PR #5 original validation records, original final holdout and V8 confirmation are excluded.

## Frozen base and optimization

All trained arms use:

- official frozen ESM-2 8M;
- frozen representations after ESM layer 3;
- direct correction only to the 20 canonical amino-acid logits;
- CA interface graph cutoff 8 A;
- mask fraction `0.15`;
- mask seed `49317`;
- optimizer AdamW;
- learning rate `0.001`;
- weight decay `0.01`;
- batch size `4`;
- gradient clipping `1.0`;
- training seed `7`;
- exactly **1 epoch**;
- CPU execution.

## Parameter-identical arms

Both trainable arms use `LocalSwapRegistrationHead(dim=320, edge_dim=16, hidden_dim=124)` and must have exactly **83,825 trainable parameters**.

- `actual`: the shared candidate-aware scorer contributes only the observed feature-to-geometry diagonal score.
- `local_swap`: the same scorer contributes observed score minus log-mean-exp over the identity plus **all single-transposition assignments**.

Both arms are initialized from the same seed and use the same architecture parameters; only the deterministic readout rule differs. The runner must abort if parameter counts differ or if state-dict parameter names differ.

The official frozen ESM-2 8M is a third no-training reference.

## Frozen registration control

For evaluation only, deterministically rotate target-source indices by one position within each receiving binder residue's incoming interface neighbourhood whenever at least two incoming edges exist.

This changes only target-feature-to-geometry registration. It preserves:

- binder receiver identity;
- target-source multiset per receiver;
- geometry/edge-feature slots;
- edge count;
- masked labels and mask positions;
- model weights.

Define registration utility:

`U = NLL(rolled registration) - NLL(actual registration)`.

Positive `U` means the observed registration is more useful than the matched reassignment.

## Pre-training coverage gate

Before fitting, count masked development residues whose receiving binder node has at least two incoming interface edges. Abort without fitting if fewer than **25** such masked residues exist. This is a data/identifiability coverage gate, not an outcome threshold.

Report eligible masked residues, total masked residues and number of examples with at least one eligible masked residue.

## Frozen readouts

For frozen ESM and both trainable arms record:

1. development canonical-20 family-macro NLL;
2. residue-micro NLL/top-1/top-5;
3. paired family-level NLL difference versus frozen ESM;
4. rolled-registration family-macro NLL;
5. paired actual-versus-rolled family bootstrap interval;
6. registration utility `U`;
7. scalar gate after one epoch;
8. trainable parameter count;
9. structurally zero-gradient training sample/mask counts;
10. pre-training registration-eligible masked-residue coverage.

## Predeclared escalation rule

This one-seed/one-epoch screen is too small for a scientific success claim. Escalate to a separately frozen multi-seed development comparison **only if all three conditions hold**:

1. `local_swap actual family-macro NLL - actual-arm actual family-macro NLL <= +0.02`;
2. `local_swap registration utility > 0`;
3. `local_swap registration utility - actual-arm registration utility > 0`.

Conditions 2–3 deliberately use direction only, not a magnitude selected from V12. Their purpose is to screen whether the matched-null operator produces the intended direction before spending compute. Any later multi-seed study must use stronger uncertainty-aware decision rules frozen separately.

If any condition fails, do not change the seed, epoch count, width, learning rate, mask pattern, local-null definition or threshold after seeing the result. Preserve the result and do not open protected data.

## Interpretation limits

Native masked-residue reconstruction is not binding affinity, interaction free energy, experimental sequence utility or proof of specificity. This smoke tests optimization and assignment sensitivity only.

A pass does not establish novelty. A fail does not prove historical non-originality. The protected final holdout remains sealed in either case.
