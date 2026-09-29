# Post-Gate C novelty audit and exploratory redesign — 29 September 2026

## Evidence that changes the plan

The frozen 292/58/58 diagnosis completed 18 Stage C replications. All six scope/geometry groups failed the registered three-seed family-bootstrap gate; each cross/both seed had a positive 95% upper bound. The best group mean NLL (both/frames 2.71606) was only a small, uncertain improvement over frozen ESM-2. The reserved final test was not scored. See the immutable PR #5 Stage C archive.

The central problem is now **unreliable target-interface utility**, not a missing GATv2 variant. An unconditional residual can exploit target sequence or binder-internal structure without extracting the correct pose. Increasing model capacity or running G+/G− margin training on this checkpoint could reward a shortcut. A new mechanism must first demonstrate that target *geometry* adds reproducible information beyond target sequence, graph density and binder fold.

## Fresh close-prior comparison

| Primary work | Established mechanism | Consequence for this project |
|---|---|---|
| [Brody et al., GATv2](https://arxiv.org/abs/2105.14491) | Dynamic graph attention | The graph attention operator is established. |
| [LM-Design](https://proceedings.mlr.press/v202/zheng23a.html) | Structural adapters in protein language models for sequence design | Internal structural conditioning is established. |
| [SPURS](https://www.nature.com/articles/s41467-025-67609-4) | Adapter injects ProteinMPNN structural features into frozen ESM-2 for stability prediction | Frozen ESM-2 structural rewiring is established, although the endpoint differs. |
| [EvoStruct](https://arxiv.org/abs/2605.21485) | Equivariant structural GNN to frozen PLM through cross-attention for CDR design | Structural cross-attention for binder design is established. |
| [SurfDesign](https://arxiv.org/abs/2606.07567) | Surface equivariant messages integrated with a pretrained PLM for binder and enzyme design | Richer geometry plus PLM is established. |
| [Refold](https://arxiv.org/abs/2603.14350) | Dynamic Utility Gate suppresses unreliable structural priors | A trust or no-harm gate alone is established. |
| [LOGICA](https://arxiv.org/abs/2606.18703) | Gated context adapters and contrastive learning of native token likelihoods | Native-head preservation and logit-space contrast are established. |
| [DR-GATv2 publisher article](https://iieta.org/journals/isi/paper/10.18280/isi.310615) | ESM-2 embeddings plus residual GATv2 for interface labels | The pair of named components is established. |

This bounded comparison does **not** establish an original architecture. The tentative research niche is a *matched-pose geometry-utility protocol* for masked binder residue likelihood with an explicit separation of target sequence, pose and binder fold, and family-level no-harm reporting. No exact full match was established in these sources, but priority cannot be proven from this search. A paper would need a stronger exact-mechanism search, serious matched baselines, independent data and reproducible gains.

## Exploratory redesign candidate: factorized target message

Implement a small research-only candidate that keeps the frozen ESM-2 hook and native token head but separates:
1. target sequence context with a graph-free pooled target message;
2. pose context with a cross-interface graph message whose target hidden states are zeroed, leaving only geometry features and connectivity;
3. binder intrachain context as the existing branch.

Each channel gets its own zero-initialized bounded scalar gate; a combined candidate adds the channels from the same pre-update masked binder state. Compare capacity-matched single-channel and joint conditions, graph connectivity/degree controls, and a target-swap or matched wrong-pose control. This is a *factorization and attribution experiment*, not a claim that the architecture is novel. If the pose-only channel fails, do not promote the joint architecture. If the sequence-only channel accounts for gains, report that rather than calling it target geometry. If a new pose-dependent effect appears, require an independent family-separated confirmation before moving to paired G+/G− training.

The first implementation can be tested on synthetic graphs for shape, mask isolation, zero-gate identity, rotation/translation invariance and gradient flow. Those tests establish software behavior only. A new study protocol must predeclare a distinct validation resource or nested selection so the 58 Gate C validation examples are not used repeatedly as a final gate. The original final-test split remains sealed.

## Decision boundaries

- PR #5 is the negative diagnosis checkpoint and must remain reviewable.
- This branch is an exploratory successor. No paper novelty or biological benefit is claimed by its code alone.
- Do not silently change the frozen Stage C protocol or reuse its final holdout to choose a replacement.
- The final matched G+/G− architecture remains gated by independently confirmed target-pose utility.
