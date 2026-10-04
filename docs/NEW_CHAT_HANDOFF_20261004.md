# New-chat handoff — novelty-first successor research — 2026-10-04

This file exists because ChatGPT conversation context can be lost. Treat GitHub as authoritative.

## Repository

Repository: `deveshwarnaskar/esm2-gatv2-interface-research`

Preserve draft PR #5 and draft PR #6 as the historical negative/diagnostic record. Do not erase or rewrite failed experiments.

Active successor branch:
`research/counterfactual-interface-contribution-20261004`

Current head at this handoff:
`c3e7e79` — `Record ProteinMPNN target-context warning`

Important commits immediately below it:
- `ce4cc40` — `Add counterfactual interface residual scaffold`
- `4daef4f` — `Document counterfactual interface residual successor`

Separate novelty-planning branch:
`research/novelty-first-successor-concept-20261004`

That branch contains the prior-art/claim-boundary/Week-1 planning documents and guarded Gemini worker protocol.

Separate bounded worker branch:
`worker/baseline-intervention-001`
Current head at this handoff:
`d289c6a` — `Add ProteinMPNN target-pose intervention harness`

The worker branch was reviewed enough to confirm its focused tests pass:
`tests/test_intervention.py`: 3 passed.

The successor scaffold was also targeted-tested:
`tests/test_counterfactual_residual.py`: 5 passed.

Do not merge the worker branch blindly. Review diff, semantics, provenance, and compatibility with the active successor branch first.

## Scientific status

Old CIGAT is NOT the final novel architecture.

Old CIGAT used:
- frozen ESM-2 8M sequence representations;
- target-to-binder residue graph;
- GATv2 structural messages;
- gated residual injection into binder hidden states;
- masked binder residue reconstruction.

This broad class collides with existing structural-PLM / inverse-folding work. Do not claim novelty for:
- ESM-2 + structure;
- GNN/GATv2 on protein geometry;
- generic structure-conditioned masked residue prediction;
- complex inverse folding;
- target-conditioned sequence design in broad form;
- residue attention;
- docking-pose classification/ranking;
- generic structural trust/utility gates.

Important close prior work already identified includes PST, ProteinMPNN, LM-Design, RLA, SurfDesign, EvoStruct, SPURS, Refold, docking/decoy rankers, and AlphaFold-family confidence methods.

## Candidate successor architecture

Working internal name only:
`Counterfactual Target-Interface Residual Designer`

Primary task:

INPUT
- target amino-acid sequence `T`
- target 3-D structure `X_T`
- candidate binder backbone `X_B`
- optional fixed binder residues/context `S_B_fixed`
- binder design mask `M`
- one target-binder pose `G` at inference

OUTPUT
- 20-amino-acid probability distribution for every designable binder position
- binder-only distribution `P0`
- explicit target-interface amino-acid logit residual `delta_z(G)`
- diagnostic residue-level target-interface contribution
- candidate binder sequences

The system is an inverse-folding / binder-sequence-design model. It does NOT generate a backbone, does NOT predict folding, and is NOT a generic docking classifier.

### Binder-only path

The binder-only foundation MUST NOT see the target:

`b_i = BaseEncoder(X_B, S_B_fixed)_i`

`z0_i = BaseHead(b_i)`

`P0_i = softmax(z0_i)`

Use an established strong inverse-folding representation where practical. Do not rebuild generic ProteinMPNN-like capability merely to rename it.

### Target/interface residual path

Encode target identity and pose-specific geometry separately:

`hT_j = TargetEncoder(T, X_T)_j`

`m_i(G) = CrossGeom(b_i, {(hT_j, e_ij(G))})`

`delta_z_i(G) = ResidualHead(m_i(G), b_i)`

Center the amino-acid residual:

`delta_z_i <- delta_z_i - mean_a(delta_z_i[a])`

Then:

`zG_i = z0_i + delta_z_i(G)`

`PG_i = softmax(zG_i)`

The cross-interface operator may be GATv2, geometric attention, or an equivariant layer. That operator is infrastructure, not the novelty claim.

### Counterfactual training

For exactly the same target, binder backbone, binder sequence labels/context and design mask, use:
- `G+`: native or accepted near-native pose
- `G-`: physically plausible wrong pose

Define realized marginal target-interface contribution:

`U_i(G) = log PG_i(y_i) - log P0_i(y_i)`

Core ranking objective on interface residues:

`L_CF = sum_i max(0, margin - U_i(G+) + U_i(G-))`

Meaning:
The correct target pose should contribute more useful residue-specific sequence information than a credible wrong pose.

Also enforce:
- binder-only path invariant to all target interventions by construction;
- no cross-interface edges -> zero residual;
- non-interface residues stay close to binder-only prediction;
- target-identity shuffle/ablation at fixed geometry weakens target-specific chemical contribution.

A generic sigmoid gate is NOT the novelty. If used, it is only an ablation/engineering option.

## Candidate novelty claim boundary

The candidate contribution, only if final literature collision checks and experiments support it, is:

`Explicit decomposition and learning of the residue-level marginal sequence-design contribution of a target interface under matched physical pose interventions, used as an identifiable target-specific correction to a binder-only inverse-folding distribution.`

Do NOT call this novel yet. It remains a candidate claim.

The key scientific test is not overall native-sequence NLL. It is whether strong existing inverse-folding systems fail to reliably use the correct target pose as incremental residue-level sequence information, while the new mechanism succeeds on prospectively separated families and unseen decoy sources.

## Immediate evidence priorities

1. Finish exact-mechanism collision audit for the narrow candidate claim.
2. Establish matched baselines under identical binder backbone/design masks:
   - binder-only ProteinMPNN
   - full-complex ProteinMPNN
   - PST historical control
   - LM-Design / SurfDesign / RLA where reproducibly feasible
   - docking-quality controls where appropriate
3. Use established physically credible native/near-native and wrong-pose resources; do not keep inventing arbitrary rigid transforms indefinitely.
4. Keep original reserved final holdout untouched until architecture and protocol are frozen.
5. Do not select new architecture on historically exposed validation data.
6. Require family/domain-separated confirmation and confidence intervals for any positive claim.
7. Do not equate masked native-residue NLL with binding affinity or experimental success.

## Gemini / Antigravity rule

Gemini may be used only as a bounded coding worker, never as an unsupervised research decision-maker.

Every Gemini task must:
- name the exact branch;
- list exact files allowed to change;
- specify tests to add/run;
- forbid unrelated refactors;
- forbid changing scientific claims, dataset rules, holdout policy, or architecture without explicit approval;
- commit one bounded change;
- stop and report.

Review all Gemini diffs before integration. Never let it merge research branches by itself.

## New-chat continuation prompt

Paste this into the next ChatGPT/Work conversation:

> Continue the CIGAT-ESM2 successor research from GitHub. Treat the repository as authoritative because the previous chat hit its context limit. First inspect branch `research/counterfactual-interface-contribution-20261004` and read `docs/NEW_CHAT_HANDOFF_20261004.md`, `docs/SUCCESSOR_ARCHITECTURE_SPEC_V0_20261004.md`, `docs/SUCCESSOR_CLAIM_BOUNDARY_20261004.md`, and `docs/SUCCESSOR_WEEK1_EXECUTION_20261004.md`. Preserve PR #5/#6 negative evidence and keep the original final holdout untouched. The current successor candidate is an explicit binder-only inverse-folding distribution plus a counterfactually supervised target-interface amino-acid logit residual; it is NOT yet a novelty claim. Inspect the separate worker branch `worker/baseline-intervention-001` at `d289c6a` before integrating anything. Re-run relevant tests, review semantics carefully, and do not trust Gemini-generated code without review. Continue novelty-first: exact-mechanism collision audit -> matched ProteinMPNN/interventional baselines -> freeze claim boundary -> only then expand training. Do not revert to generic ESM-2+GATv2 variants, generic docking classification, or cosmetic architecture changes. Commit and push small validated checkpoints frequently.

## Current verification recorded in this handoff

Targeted worker verification:
- `tests/test_intervention.py` -> 3 passed

Targeted successor verification:
- `tests/test_counterfactual_residual.py` -> 5 passed

These are focused tests only, not a full-suite scientific validation.
