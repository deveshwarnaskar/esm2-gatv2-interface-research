# V12 nested optimization smoke — frozen protocol — 2026-10-08

**Status: FROZEN BEFORE OUTCOMES. Novelty claim: NONE. This is not independent confirmation. Original validation/final holdout: NOT IN INPUT.**

V12 has passed the symbolic/null and production-wiring gates. Before spending several multi-seed runs, this protocol asks one narrow engineering question: can the registration-centered branch optimize at all under the existing frozen-ESM reconstruction pipeline, and does it show the intended sensitivity to correct target-feature/geometry registration without an immediate large reconstruction penalty?

This experiment does **not** decide historical originality. It also does not establish measured interaction benefit.

## Data boundary

Start from the previously frozen train-derived `228/64` manifest with SHA256:

`1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae`

Discard its 64 development records entirely for this smoke test. Re-run the existing component-preserving development splitter on only its 228 training records using seed `20261008` and fraction `0.2`.

Frozen nested smoke manifest:

- SHA256: `3196a8ba4f1080f3a86864770ada63a0c8b373014c434e235bbff42cc7e868a9`
- training records: `154`
- smoke-development records: `74`
- connected components before assignment: `68`
- original 64 train-derived development records included: `0`
- original PR #5 validation records included: `0`
- original final holdout records included: `0`

This is still reused historical training material and therefore **not independent evidence**. The purpose is only a cheap optimization/mechanism screen.

## Matched model setup

Both arms use:

- official frozen ESM-2 8M;
- adapter inserted after ESM layer 3;
- native ESM-2 language-model head unchanged;
- CA interface graph at 8 A;
- mask fraction `0.15`, mask seed `49317`;
- AdamW learning rate `0.001`, weight decay `0.01`;
- batch size `4`;
- gradient clipping `1.0`;
- seed `7`;
- exactly `1` training epoch;
- CPU execution for this bounded smoke test.

Arm `standard` is the ordinary one-pass `CrossInterfaceAdapter`, GATv2, hidden width `64`.

Arm `v12` is the production `RegistrationInteractionAdapter`, hidden width `86`.

For ESM-2 8M / CA edge width 16, the trainable parameter budgets are predeclared as:

- standard: `84,033`;
- V12: `83,937`;
- V12 minus standard: `-96` parameters (`~0.11%`).

The runner must abort if the absolute gap exceeds 100 parameters.

## Registration control

For each receiving binder residue, the control rotates target-source indices across the **same incoming geometry slots** by one position whenever the neighbourhood has at least two edges.

The transform keeps fixed:

- receiver identity;
- number of incoming edges;
- edge/geometry features;
- target-source multiset per receiver;
- model weights;
- masked labels and mask positions.

Only the source-feature to geometry-slot registration changes. The transform is deterministic and label-blind.

Define registration utility as:

`NLL(rolled registration) - NLL(actual registration)`.

Positive values mean the observed registration is more useful for reconstruction than the matched reassignment.

## Frozen readouts

For each arm record:

1. training full-vocabulary masked NLL;
2. actual smoke-development canonical-20 family-macro NLL;
3. paired delta versus frozen ESM-2 on identical masks;
4. rolled-registration family-macro NLL;
5. paired actual-versus-rolled family bootstrap interval;
6. registration utility;
7. learned scalar gate;
8. trainable parameter count.

## Predeclared escalation rule

This one-seed, one-epoch smoke is intentionally too small for a scientific success claim. It only determines whether a larger development comparison is worth the compute.

Escalate to a separately frozen multi-seed development comparison **only if both**:

1. `V12 actual family-macro NLL - standard actual family-macro NLL <= +0.02`; and
2. `V12 registration utility - standard registration utility >= +0.005`.

If either condition fails, do not rescue the outcome by changing widths, masks, seed, threshold or registration transform after seeing results. Preserve the result. A failure blocks immediate empirical promotion under this learning recipe, but it does not by itself prove the architecture composition historically non-original.

## Interpretation limits

Native masked-residue reconstruction is not binding affinity, interaction free energy, or calibrated sequence-design utility. It is used here because the goal is to cheaply test whether the new internal constraint can learn and whether its output depends on the correct feature/geometry registration.

The experimentally paired structure gate from V7 remains failed. This smoke protocol does not change that fact and does not substitute modeled or reconstruction data for independent experimental target-switch evidence.
