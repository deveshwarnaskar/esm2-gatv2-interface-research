# V14 nested optimization smoke — frozen protocol — 2026-10-08

**Status: FROZEN BEFORE OUTCOMES. Novelty claim: NONE. This is not independent confirmation. Original diagnosis validation/test and original final holdout are NOT IN INPUT.**

## Data boundary

Use only the 292 `train` records from diagnosis manifest `446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`. No record from that manifest's validation or test split is copied into this smoke.

A deterministic connected-component split was frozen over every known leakage identity used by repository validation: PDB ID, official cluster, source hash, exact chain sequence, and external homology-group ID. Whole components are assigned together.

Frozen V14 smoke manifest:

- SHA256: `cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13`
- training records: `234`
- smoke-development records: `58`
- test records: `0`
- connected components: `110`
- largest component: `50`
- parent validation records included: `0`
- parent test records included: `0`
- original final holdout scored: `false`

This is reused historical training material and is only a cheap mechanism/optimization screen.

## Matched model setup

All arms use official frozen ESM-2 8M, CA interface geometry at 8 A, mask fraction `0.15`, mask seed `49317`, AdamW learning rate `0.001`, weight decay `0.01`, batch size `4`, gradient clipping `1.0`, seed `14`, exactly `1` epoch, and CPU execution.

Arm `standard` uses the ordinary one-pass `CrossInterfaceAdapter` after ESM layer 3 with GATv2 and hidden width `64`.

Arm `v14` uses `TriadicRegistrationLogitAdapter` with ESM representation layer 3 and hidden width `86`; it adds only the purified 20-AA triadic residual directly to canonical amino-acid logits.

Predeclared trainable parameter budgets:

- standard: `84,033`
- V14: `84,023`
- V14 minus standard: `-10`

The runner aborts if the absolute parameter gap exceeds 100.

## Registration control

For each receiving binder residue, deterministically rotate target-source indices across the same incoming geometry slots by one position whenever at least two incoming edges exist. Receiver IDs, edge features, edge count, source-feature multiset, model weights, mask positions, and labels remain fixed. Only target-feature-to-geometry registration changes.

Define registration utility as:

`NLL(rolled registration) - NLL(actual registration)`.

Positive utility means the observed registration is more useful than the matched reassignment.

## Frozen readouts

For each arm record training masked NLL, actual smoke-development canonical-20 family-macro NLL, paired delta versus frozen ESM-2, rolled-registration NLL, paired actual-versus-rolled bootstrap interval, registration utility, final gate value, structurally zero-gradient sample count, and trainable parameter count.

## Predeclared escalation rule

To avoid post-outcome rescue, reuse the same numerical promotion rule that V12 had to satisfy:

1. `V14 actual family-macro NLL - standard actual family-macro NLL <= +0.02`; and
2. `V14 registration utility - standard registration utility >= +0.005`.

Both must pass. If either fails, do not alter width, seed, mask rule, threshold, registration transform, or epoch budget to make V14 pass. Preserve the negative result and do not escalate V14 under this recipe.

## Interpretation limits

Masked native-residue reconstruction is not binding affinity, experimental interaction energy, or independent design validation. Passing this smoke would only justify a separately frozen larger development test. Failing it blocks immediate V14 promotion but does not prove historical non-originality.
