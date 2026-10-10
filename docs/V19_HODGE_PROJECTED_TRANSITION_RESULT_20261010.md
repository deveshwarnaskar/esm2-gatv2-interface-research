# V19 Hodge-projected transition-field successor — result — 2026-10-10

**Status: `V19_HODGE_PROJECTED_TRANSITION_FAIL` for the projected generator; raw transition field shows a positive capability result. Novelty claim: NONE. Protected holdouts remain SEALED.**

The frozen successor learned a complete target-conditioned 20x20 amino-acid transition field `F`, then Hodge-projected its antisymmetric part to an integrable 20-state potential for sequence generation. Quantitative centered MSE trained raw `F_wm`; target-choice CE trained only the Hodge-gradient score.

## Results

| Component | Bait-macro target-profile Spearman | Centered profile RMSE | Top-1 |
|---|---:|---:|---:|
| A target-independent | 0.000000 | 0.801408 | 0.015339 |
| B scalar transition scorer | 0.203911 | 0.803860 | 0.022465 |
| C direct V19 state energy | 0.182162 | 0.800671 | **0.024285** |
| P_state Hodge-projected generative component | 0.163661 | **0.787707** | 0.015032 |
| P_total raw 20x20 transition field | **0.215340** | 0.794144 | 0.017739 |

`P_state-A = +0.163661`, 95% bait-bootstrap CI `[+0.126344,+0.201687]`.

`P_state-B = -0.040250`, 95% CI `[-0.072137,-0.007074]`.

`P_state-C = -0.018501`, 95% CI `[-0.044290,+0.007365]`.

P_state beat A in 97.06% of held-out baits. Hodge diagnostics passed (`max |mean(E)| = 8.20e-9`; maximum residual row-divergence `1.16e-6`). Model parameter count was 7,840, close to scalar B's budget.

## Frozen decision

The projected generator fails because it is not within 0.02 of B and does not exceed C. Do not tune the projection, hidden width, thresholds, or loss on this endpoint.

The important positive finding is separate: the **raw pairwise transition field itself** reached target-profile Spearman `0.215340`, exceeding scalar B (`0.203911`) while also improving centered RMSE (`0.794144` vs `0.803860`). Thus target-specific information is present in the learned transition field, but forcing that field through a single integrable amino-acid state potential discards useful signal.

## Architectural implication

The evidence now argues against insisting that all experimentally useful target-specific mutation signal must be representable by an absolute 20-state potential. A better-motivated sequence architecture is a **reference-conditioned target-specific mutation kernel**: start from a structurally compatible ProteinMPNN sequence and use the experimentally supervised transition field directly to define a normalized 20-amino-acid refinement distribution conditional on the current/reference residue. This preserves the strong non-integrable transition signal instead of projecting it away.

This implication does not itself prove that such a mutation kernel is novel or improves actual binder design. Before promotion it requires (1) exact prior-art audit and (2) a prospectively frozen candidate-amino-acid ranking gate on held-out bZIP baits.

Raw result: `results/v19_hodge_projected_transition_20261010/result.json`.
