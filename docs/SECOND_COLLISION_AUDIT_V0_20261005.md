# Second collision audit of the frozen V0 residual specification

5 October 2026. This applies to `SUCCESSOR_ARCHITECTURE_SPEC_V0_20261004.md`, `SUCCESSOR_MECHANISM_PILOT_CONFIG_20261005.md`, and `src/interface_esm/counterfactual_residual.py` on `research/counterfactual-interface-contribution-20261004`. It is an exact-mechanism check **before training**. It does not rewrite the frozen Dockground split or prior negative evidence.

## Algebraic finding

V0 defines `U_i(G) = log P_G(y_i) - log P0(y_i)` for a fixed binder-only foundation and the *same* target/binder/label/design position in native and wrong poses. Therefore:

`U_i(G+) - U_i(G-) = log P_G+(y_i) - log P_G-(y_i)`.

The P0 term cancels **exactly**, including in the implemented hinge `relu(margin - U_i(G+) + U_i(G-))`. The counterfactual ranking loss is thus ordinary per-residue contrastive conditional sequence likelihood over two poses. The explicit P0 residual can still aid interpretation, native NLL, inference and exact no-edge behavior, but this primary loss does **not** mathematically train an incremental effect relative to P0 beyond a pose-conditioned likelihood ranker. A positive `Delta_pose` alone cannot identify a new target-interface-utility mechanism or predict binding.

## Closest collisions and distinctions

| Established primary work | Mechanism collision with V0 | Unverified or material distinction |
|---|---|---|
| [ProteinMPNN paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9997061/) and [official code](https://github.com/dauparas/ProteinMPNN) | Complex inverse folding and explicit positive/negative weighted state logits; fixed chains and residues. | No reported training of a same-target wrong-pose residual in this source. Full-backbone eight-complex matched-pose pilot here gave mean `Delta_pose = -0.2573`, 2/8 positive, CI `[-0.4880,-0.0340]`, which is a limited negative baseline, not a global absence claim. |
| [RedNet paper](https://www.biorxiv.org/content/10.64898/2026.05.09.722041v1) and [public inference code](https://github.com/zw2x/rednet_public) | Target-aware residue-level AA design and contrastive decoding for folding/affinity/selectivity across target contexts. | Published abstract and README do not establish whether its training uses matched wrong *poses of the same target*. Its released benchmark/weights should be inspected and used where input/compute permit. |
| [LOGICA](https://arxiv.org/abs/2606.18703) | Context-conditioned token likelihood and contrastive learning directly in logit space; local token contributions and generation. | Its reported contexts include biological partners, but the cited formulation does not establish paired physically controlled target–binder pose training. |
| [Refold](https://arxiv.org/abs/2603.14350) | Frozen inverse-folding base logits plus a per-residue correction and learned utility gate. | Correction is a retrieved structural-template prior, not target–binder geometry. V0 correctly excludes the generic gate from its core claim. |
| [PeptideMPNN](https://www.mlsb.io/papers_2025/42.pdf), [SurfDesign](https://arxiv.org/abs/2606.07567), [EvoStruct](https://arxiv.org/abs/2605.21485) | Target/interface-conditioned binder amino-acid distributions from complex geometry, surface or antigen neighborhood. | Same-target matched plausible wrong-pose causal control is not established from these cited descriptions. Different domain and input detail matter. |
| [PIsToN](https://www.nature.com/articles/s42256-023-00715-4), [DFMDock](https://github.com/Graylab/DFMDock) | Native/decoy ranking with interface geometry and contrastive energy. | They score poses, whereas V0 returns per-residue AA distributions. This output distinction alone is insufficient if the claimed win is only a pose-likelihood rank. |

## Verdict and next gate

**Broad V0 architectural novelty is rejected.** Base plus centered target logit residual, contrastive pose likelihood, target-identity shuffle, and exact no-edge null are known kinds of mechanisms and controls. The particular *combination* is not a novelty claim. The bounded search has not established a literal prior implementation of all V0 inputs, intervention pairs and output constraints, nor has it established that no such implementation exists.

The frozen 20-train / 6-development Dockground split and code remain recoverable as a **diagnostic prototype**. Do not present a positive six-component pilot as a novel model. Before expensive successor training, inspect RedNet/LOGICA full methods and released code; compare the actual task/input/decoding/objective, and predeclare a baseline that tests more than `log P_G+ - log P_G-`. Reassess whether the project has enough binder-specific, physically credible, family-separated data and an independent decoy source. The current Dockground pairs are generic protein interfaces with unrefined alternative poses; their status as experimentally useful binder-design examples is unestablished.

If a distinct, testable sequence-design capability remains after that audit, freeze a revised architecture and a new second exact-mechanism collision audit before training. Otherwise report the benchmark and negative result. The original validation and final holdout remain untouched for selection.
