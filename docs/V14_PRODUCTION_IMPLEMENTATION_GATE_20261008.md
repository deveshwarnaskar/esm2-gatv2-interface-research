# V14 local-swap registration evidence — production implementation gate — 2026-10-08

**Status: `IMPLEMENTATION_GATE_PASS`. Empirical benefit: UNTESTED. Novelty claim: NONE. Original validation/final holdout: SEALED. PR #5/#6 and all earlier negative checkpoints remain untouched.**

This checkpoint implements the V14 candidate after the algebraic gate passed. It does not reinterpret the negative V12 smoke and does not rescue V13's rejected full-permutation normalizer.

## Production block

`src/interface_esm/local_swap_registration.py` adds a candidate-aware local-registration evidence head and a frozen-ESM wrapper.

For each receiving binder residue with `M` incoming target-interface edges, the shared scorer builds a `M x M x 20` tensor. Row `j` is target feature `j`, column `k` is fixed geometry slot `k`, and the final axis is the 20 canonical amino-acid candidates.

The observed assignment score is the mean diagonal. Every unordered pair of slots defines one exact transposition score using four tensor entries, so the complete local null contains

`1 + M(M-1)/2`

registrations: the identity plus every one-swap reassignment. The V14 evidence for each amino-acid candidate is the observed score minus log-mean-exp over this local matched null.

The head uses a scalar zero-start gate and writes the resulting 20-vector directly into the canonical amino-acid vocabulary logits of frozen ESM-2. Noncanonical ESM vocabulary logits are unchanged. This direct-logit wiring avoids V12's semantic problem in which a hidden-space centered correction was subsequently transformed by nonlinear frozen layers before becoming probabilities.

## Parameter-identical attribution control

`LocalSwapRegistrationHead` has two modes with the exact same parameters and state-dict keys:

- `local_swap`: observed score minus complete one-transposition log-mean-exp null;
- `actual`: observed score only, without the matched-null correction.

For ESM-2 8M (`dim=320`), CA edge width 16 and hidden width 124, both modes have exactly **83,825 trainable parameters**. This exact-capacity control is the primary future attribution baseline; it is cleaner than comparing the V14 operator only against a differently parameterized GATv2 module.

For historical context, the V12 smoke's ordinary GATv2 arm had 84,033 trainable parameters, but that is not the primary V14 operator-control comparison.

## Mathematical/computational contracts

The implementation preserves the frozen V14 claims:

- additive target-feature-only + geometry-only + constant pair scores yield zero local-swap evidence;
- candidate-specific common shifts across all registrations cancel;
- jointly relabeling target-feature and geometry-slot indices leaves the evidence unchanged;
- every counterfactual exactly preserves target-feature and geometry-slot multiplicities;
- neighbourhoods with fewer than two incoming edges return zero V14 correction;
- the local null grows quadratically after the pair tensor is formed;
- V14 remains explicitly local: it does not equal the rejected V13 full-permutation partition and does not claim global assignment optimality.

## Software verification

`tests/test_local_swap_registration.py` covers eight focused contracts, including explicit transposition equality, additive cancellation, common-shift/relabel invariance, zero-start identity, input-edge-order invariance, parameter-identical ablation, one-edge null behavior, direct canonical-logit wiring and frozen-backbone gradients.

On the exact synced branch:

- focused V14 suite: **8 passed in 1.31 s**;
- complete repository suite: **161 passed, 3 skipped in 4.66 s**.

The zero-start V14 wrapper reproduces the frozen ESM logits exactly. Opening the gate changes canonical amino-acid logits while leaving noncanonical vocabulary logits and BOS/EOS logits unchanged. The trainable gate receives a gradient while all ESM parameters remain without gradients.

## What this gate does not establish

It does not establish improved reconstruction, measured interaction benefit, unseen-family transfer, calibrated design probabilities, or historical first-ever novelty. Generic likelihood ratios, log-sum-exp, contrastive energy models, target conditioning and inverse folding are prior art.

The bounded mechanism audit has not yet found the exact V14 local-swap protein-design composition, but absence in the inspected set is not global novelty proof.

## Next gate

Before any result is observed, freeze one tiny train-derived development screen comparing `local_swap` against the parameter-identical `actual` arm and the frozen ESM baseline. The screen must use only the already-reproducible nested 154/74 training-derived manifest and must not open any original validation/final-holdout or V8 confirmation data.

The cheap screen is only an escalation decision. A passing one-seed result would authorize a separately frozen multi-seed development comparison; it would not establish a scientific success claim.
