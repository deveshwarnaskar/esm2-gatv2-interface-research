# V15 interaction-purified attention — nested optimization smoke freeze — 2026-10-08

**Status: FROZEN BEFORE OUTCOMES. Novelty claim: NONE. This is a train-derived engineering/mechanism screen, not independent confirmation. Original validation/final holdout and V8 confirmation are excluded.**

## Data boundary

A fresh component-preserving development split was derived only from the frozen diagnosis training partition, after V14 had already been terminated.

- parent diagnosis manifest SHA256: `446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`;
- split seed: `20261015`;
- requested development fraction: `0.2`;
- connected components: `103`;
- train records: `229`;
- smoke-development records: `63`;
- frozen V15 manifest SHA256: `1de60bcc10cf83473d191036e1fd106f4c3a2053e7e83c18972a1c9fd28efc53`.

The splitter omits all original validation/test records before connected-component assignment. This is still adaptively reused historical training material and is not independent evidence.

## Matched arms

Both trainable arms use official frozen ESM-2 8M, adapter insertion after layer 3, the same CA interface graph at 8 A, and the exact same V15 adapter parameters/value path.

- `raw`: ordinary observed-edge GATv2 compatibility scores;
- `interaction_centered`: full local target-feature x geometry compatibility matrix, exact two-axis centering, observed diagonal used for softmax routing.

Both use hidden width 64 and exactly **84,033 trainable parameters**. They must begin from identical parameter tensors; the runner aborts if their initial state digests differ.

The frozen ESM-2 model is a no-training reference.

## Optimization

- seed `15`;
- exactly 1 epoch;
- mask fraction `0.15`;
- mask seed `49317`;
- AdamW learning rate `0.001`;
- weight decay `0.01`;
- batch size `4`;
- gradient clipping `1.0`;
- CPU execution.

Training uses ordinary masked native-residue cross-entropy only. No registration term is added to the objective for this first V15 screen.

## Registration control

At evaluation only, rotate target-source identities by one position within each receiving binder residue's incoming edge neighborhood when at least two edges exist. Receiver identity, target-source multiset, geometry slots, labels, mask positions and weights are unchanged.

Registration utility is

`U = NLL(rolled registration) - NLL(actual registration)`.

Positive `U` means the observed target-feature/geometry registration is more useful than the matched reassignment.

## Pre-training coverage gate

Before training, count smoke-development masked residues whose binder receiver has at least two incoming interface edges. Abort without fitting if fewer than **25** masked residues are registration-eligible. This is a support check, not an outcome threshold.

## Frozen readouts

Record for both trainable arms and frozen ESM:

1. family-macro canonical-20 NLL;
2. residue-micro NLL/top-1/top-5;
3. paired NLL difference versus frozen ESM;
4. rolled-registration family-macro NLL;
5. actual-versus-rolled paired family bootstrap interval;
6. registration utility;
7. final scalar gate;
8. trainable parameter count;
9. initial adapter digest;
10. registration-eligible mask coverage.

## Predeclared escalation rule

Escalate V15 to a separately frozen multi-seed development comparison **only if all three conditions hold**:

1. `centered actual family-macro NLL - raw actual family-macro NLL <= +0.02`;
2. `centered registration utility > 0`;
3. `centered registration utility - raw registration utility > 0`.

The two routing conditions are directional because this is a one-seed engineering screen. A later multi-seed comparison, if authorized, must freeze an uncertainty-aware rule before outcomes.

If any condition fails, terminate V15 as the leading candidate under this recipe. Do not change seed, split, masks, width, epoch count, optimizer, routing rule or thresholds after seeing the result.

## Interpretation limits

A pass would not establish novelty or physical benefit. Native sequence reconstruction is not binding affinity or experimental sequence utility. A fail would not prove historical non-originality. Original validation/final holdout remain sealed regardless of outcome.
