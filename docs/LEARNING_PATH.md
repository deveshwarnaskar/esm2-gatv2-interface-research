> Historical background: current implementation status, reading order and decisions are maintained in [the canonical architecture](../ARCHITECTURE.md). Earlier status estimates here are superseded.

# Learning path: read and run one concept at a time

The numbered tutorials remain only in the older `esm2-gatv2-proj` repository.
This separate repository contains research code only. The following path connects their
concepts to the new research package. Read the listed functions, trace one tensor
by hand, then run the corresponding test. Do not try to read whole repositories.

| Order | Prerequisite / idea | Original source | Local reading and exercise |
|---|---|---|---|
| 1 | Tensor shapes, indexing, gradients and modules | [PyTorch basics](https://pytorch.org/tutorials/beginner/basics/intro.html) | `graph.py`: label axes of target `[Nt,3]`, binder `[Nb,3]`, edges `[2,E]`. Trace graph residue 0 to token 1. |
| 2 | Tokenization, embeddings, masks and logits | [ESM data.py](https://github.com/facebookresearch/esm/blob/main/esm/data.py) | `objectives.py`: prove MASK replaces the answer without changing BOS/EOS or the original tensor. |
| 3 | Self-attention and residual blocks | [Attention Is All You Need](https://arxiv.org/abs/1706.03762), [ESM modules.py](https://github.com/facebookresearch/esm/blob/main/esm/modules.py) | Read `TransformerLayer.forward`. Explain query/key/value and why an intermediate change reaches the LM head. |
| 4 | ESM-2's actual forward pass | [esm2.py](https://github.com/facebookresearch/esm/blob/main/esm/model/esm2.py), [Lin et al.](https://doi.org/10.1126/science.ade2574) | `model.py`: follow embedding -> token dropout -> transpose -> layers -> normalization -> LM head. Run zero-gate test. |
| 5 | Graph edges and distance invariance | [ProteinMPNN features](https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py) | `graph.py`: calculate one distance/RBF; rotate both coordinate sets and explain invariance. |
| 6 | Graph attention and neighbor softmax | [GAT paper](https://arxiv.org/abs/1710.10903), [GATv2 paper](https://arxiv.org/abs/2105.14491), [author code](https://github.com/tech-srl/how_attentive_are_gats) | `adapter.py`: compute scores for two neighbors. Explain why softmax must group by receiving binder residue. |
| 7 | Query-dependent ranking | [PyG GATv2Conv](https://github.com/pyg-team/pytorch_geometric/blob/master/torch_geometric/nn/conv/gatv2_conv.py) | Read the controlled ranking test; hold keys/edge features fixed and change only the query. |
| 8 | Freezing versus detaching | [PyTorch autograd](https://pytorch.org/docs/stable/notes/autograd.html) | Run gate-gradient test. Predict which parameters have zero, nonzero or absent gradients on step one. |
| 9 | Existing structural adapters | [PST](https://github.com/BorgwardtLab/PST), [SPURS](https://github.com/luo-group/SPURS), [ProSST](https://github.com/openmedlab/ProSST) | Read NOVELTY_AUDIT.md. Draw Q/K/V injection versus our between-block residual. Do not call the reduced comparator a reproduction. |
| 10 | Conditional sequence generation | [PepMLM](https://github.com/programmablebio/pepmlm), [MINT](https://github.com/VarunUllanat/mint), [ProteinMPNN examples](https://github.com/dauparas/ProteinMPNN/tree/main/examples) | Compare visible sequence/structure inputs and masking/decoding order. Explain why their NLL numbers cannot simply be pooled. |
| 11 | Model comparison and data leakage | [PINDER](https://github.com/pinder-org/pinder), [ESMC](https://github.com/Biohub/esm) | Read EXPERIMENT_MATRIX.md. Find three ways random residue splitting could leak related examples. |
| 12 | Later de novo geometry generation | [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion), [paper](https://doi.org/10.1038/s41586-023-06415-8) | Explain why fixed-backbone sequence prediction is only one stage of a design pipeline. Do not start here. |

## Suggested first coding session

Run tests, then read `graph.py`, `adapter.py`, `model.py`, `objectives.py`, and
`baselines.py` in that order. Use the same four-residue artificial binder as the
tests; these are fabricated arrays for software verification, not a real complex.
Write down every tensor shape beside the line that creates it. Then explain
`test_gate_learns_then_message_weights_receive_gradients` without running it.

Questions worth being able to answer: Why are embeddings not logits? Why does a
single-neighbor softmax discard score-only geometry? Why is sigmoid(0) not a zero
gate? Why must frozen downstream layers retain autograd? Why does rotating only
the binder differ from rotating the whole complex? Why can passing all tests
still yield a model that performs worse than ESM-2?

## When extending the code

Also read [LM-Design's paper](https://proceedings.mlr.press/v202/zheng23a.html) and
its [official ByProt implementation](https://github.com/BytedProtein/ByProt).
Compare its structural-adapter design with ours before claiming a new method.

Keep changes small and check the relevant invariant first. Cite the original
method next to borrowed concepts, state what was changed, and record dependencies
and source revisions. Compare any future batched/vectorized implementation against
this reference on identical inputs and gradients before replacing it. External
code and weights retain their upstream licenses; citing a repo is not a license.
