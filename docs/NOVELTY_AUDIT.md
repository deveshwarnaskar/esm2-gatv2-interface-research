# Novelty audit

## Reassessment correction

The first version omitted **LM-Design**, a direct and important precedent:
[ICML 2023 paper](https://proceedings.mlr.press/v202/zheng23a.html),
[official ByProt repository](https://github.com/BytedProtein/ByProt). It adds
structural adapters to protein language models for sequence design and evaluates
complexes. Therefore the proposed task is more directly covered by prior art than
the original list alone suggested. The exact sparse asymmetric implementation may
differ, but that is not enough to establish research novelty. LM-Design is a
required comparator for a serious design claim.

The revised research question in [RESEARCH_DECISION.md](RESEARCH_DECISION.md)
concerns the benefit/harm tradeoff of geometry conditioning under plausible errors.
It is a hypothesis, not a confirmed unexplored niche. Further search also found
[PROSOUNDS, August 2026](https://doi.org/10.1093/bioinformatics/btag436),
[author code](https://github.com/TeresaZhouTamu/PRO-SOUNDS), on uncertainty-weighted
activation steering for protein property optimization. This is adjacent to the
proposed reliability extension; uncertainty-aware steering cannot itself be
claimed as new. Follow-up queries included `LM-Design structural adapter protein
language model github Zheng 2023` and `protein inverse folding uncertainty
structure noise adapter language model 2026`. Primary papers/repositories were
checked; no independent reproduction was performed.

**Search date: 2026-09-21. Verdict: a defensible experiment, not established
first-ever novelty.** No publication readiness or improvement has been established.
This is a bounded literature and GitHub audit, not an exhaustive systematic review.

## Exact candidate contribution

Evaluate one zero-initialized, gated, asymmetric target-to-binder 3-D GATv2
residual adapter inserted between frozen ESM-2 blocks, using invariant interface
edge features to alter binder hidden states and the original ESM-2 amino-acid
logits. Test whether it improves masked interface residue prediction on unseen
target families, and whether gains survive information-matched structural and
sequence controls, wrong-interface interventions and a GAT comparison.

This combination and evaluation protocol are the candidate contribution. Each
component already has precedents. A search failure to find an identical stack
does not establish priority, and a slightly different stack is not automatically
a meaningful scientific advance.

## Closest prior work

| Work and original sources | Established overlap | What remains different or unresolved |
|---|---|---|
| **PST**, [paper](https://arxiv.org/abs/2401.14819), [official code](https://github.com/BorgwardtLab/PST) | Structural GNN features injected into ESM-2 attention Q/K/V; frozen-backbone structural training is already available, including small backbones. | Our prototype uses a directed target-to-binder residual between blocks. This is a conditioning/task distinction, not invention of internal structure fusion. An official PST comparison is still needed. |
| **SPURS**, [published paper](https://www.nature.com/articles/s41467-025-67609-4), [code](https://github.com/luo-group/SPURS) | ProteinMPNN structural features rewired into ESM-2 through adapters for stability prediction. | Binder-interface MLM differs from supervised stability prediction. Do not claim the first structure adapter in ESM-2. The paper was published online December 2025 and appears in volume 17 (2026); the old conversation's year shorthand was incomplete. |
| **ProSST**, [paper](https://proceedings.neurips.cc/paper_files/paper/2024/file/3ed57b293db0aab7cc30c44f45262348-Paper-Conference.pdf), [code](https://github.com/openmedlab/ProSST) | Protein sequence/quantized-structure modeling with disentangled attention. | Our geometry enters as continuous pairwise interface features, not structural tokens. This does not establish superiority over structure-aware PLMs. |
| **MINT**, [paper](https://www.nature.com/articles/s41467-025-67971-3), [code](https://github.com/VarunUllanat/mint) | Cross-chain sequence attention built on ESM-2 for protein interactions. | Explicit distance-conditioned sparse target-to-binder graph differs from sequence-level inter-chain conditioning. Cross-chain ESM modeling itself is prior art. |
| **PepMLM**, [paper](https://doi.org/10.1038/s41587-025-02761-2), [code](https://github.com/programmablebio/pepmlm) | Target sequence conditions reconstruction of a fully masked peptide-binder region using an ESM-2-derived model. | The proposed scaffold additionally receives complex geometry, and first tests partial masking. Target-conditioned generation and span masking are not new. |
| **ProteinMPNN**, [paper](https://doi.org/10.1126/science.add2187), [code](https://github.com/dauparas/ProteinMPNN) | Backbone-conditioned sequence design, including fixed/designable chains and multichain settings. | Our experiment adapts a frozen sequence prior. The conditional design problem is already established, and ProteinMPNN is an essential strong baseline. |
| **LigandMPNN**, [original code and paper links](https://github.com/dauparas/LigandMPNN) | Sequence design using richer atomic environmental context, including non-protein context. | Sparse C-alpha features are less informative. Environmental conditioning is not novel; ligand tasks are outside this MVP. |
| **DR-GATv2**, [publisher paper](https://www.iieta.org/journals/isi/paper/10.18280/isi.310615) | ESM-2 embeddings plus structural/physicochemical features in residual GATv2 for residue-level interaction-site classification. Online 30 June 2026. | Classification downstream of embeddings is distinct from changing ESM amino-acid logits. No official implementation was verified in this audit; reported performance was not reproduced. |
| **ESM-GearNet**, [paper](https://arxiv.org/abs/2303.06275), [code](https://github.com/DeepGraphLearning/ESM-GearNet) | Joint protein sequence/structure representation learning with ESM-2 and structure encoders. | Fusion in general is established. A graph-conditioned binder reconstruction evaluation is a narrower question. |
| **gato**, [author repository](https://github.com/dacarlin/gato) | Explicit GATv2-based structure-conditioned amino-acid prediction, with geometric graph features. | GATv2 for inverse folding is already implemented publicly. This repository does not by itself establish an identical internal ESM adapter. Repository claims are not treated as independently reproduced results. |
| **ESM-IF1**, [official multichain inverse-folding examples](https://github.com/facebookresearch/esm/tree/main/examples/inverse_folding) | Structure-conditioned sequence prediction, including complex context. | Another essential adjacent baseline; ESM-IF1 is not ESM-2 and should not be conflated with it. |

## Additional 2026 / current findings

- **RedNet**: [May 2026 preprint](https://www.biorxiv.org/content/10.64898/2026.05.09.722041v1), [official code](https://github.com/zw2x/rednet_public). Target-aware structural binder redesign and contrastive selectivity decoding already exist. Specificity or on/off-target contrasts alone cannot be the novelty claim. Numbers from its benchmark are not transferable to ours.
- **MoMPNN / ProtAlign**: [ICLR 2026 paper](https://openreview.net/pdf?id=m826DekCpp), [code](https://github.com/Qivon7/MoMPNN). Multi-objective inverse-folding alignment and binder evaluation broaden the comparison beyond native sequence recovery. This audit checked the abstract/repository and proceedings evidence, not a full reproduction.
- **Proteina-Complexa**: [2026 preprint](https://arxiv.org/abs/2603.27950), [author project](https://research.nvidia.com/labs/genair/proteina-complexa/). Atomistic sequence/structure co-design with inference-time search raises the bar for broad claims of superior binder generation. It is a different scope and compute class from this adapter experiment.
- **Inside the Interface**: [author repository](https://github.com/riyonsam/Inside-the-Interface), found through live GitHub repository search. Its README describes ESM-2 embeddings, downstream GATv2 interface prediction and sparse-autoencoder interpretation. It strengthens the prior-art case against downstream ESM+GAT novelty. No claim of independent reproduction or peer-reviewed status is made here.

## Search record and evidence limits

Live web searches included: `Protein Structure Transformer PST ESM2 github`,
`SPURS protein stability ESM2 adapter github`, `MINT protein ESM-2`, `DR-GATv2`,
`ProSST protein sequence structure disentangled attention github`,
`ESM GearNet github protein representation`, `2026 protein binder design ESM
structural adapter graph inverse folding`, `2026 protein cross-interface GATv2`,
`2026 ESM binder adapter`, `2026 RedNet protein redesign`, and `2026 MoMPNN
inverse folding protein binder`. GitHub search for `"ESM" "GATv2"` found the
current repository and additional downstream applications, including Inside the
Interface. Primary repositories and publisher/preprint pages above were opened.

Evidence levels differ: PST's README explicitly describes Q/K/V injection;
SPURS's paper/repository establish rewiring; DR-GATv2's publisher page establishes
its classification task. We did not verify every training flag or exact layer
index in every release. In particular, the old conversation's precise SPURS
insertion-layer claim is not needed here and is not repeated as verified fact.
Some PMC page opens were blocked by a browser check; official publisher/repository
pages were used instead. Search-index snippets, crawl dates and mutable README
content cannot establish a publication priority date. No private/unreleased work
can be ruled out. Pin source versions and repeat this audit before submission.

## Defensible wording

Use: **“We investigate whether sparse asymmetric interface messages inserted
inside a frozen sequence model improve target-family-held-out binder residue
prediction, with controlled geometry and attention ablations.”**

Do not use: first-ever GATv2+ESM, first structure-aware PLM, first target-conditioned
binder generator, better protein foundation model than ESMC, proven binding,
guaranteed publication, or validated longevity intervention.

## What could strengthen the contribution

Prioritize evidence over additional modules: (1) transfer to unseen target
families, (2) improvement over a parameter-matched geometry-conditioned GAT and
mean-message control, (3) correct geometry beating matched decoys that retain
contact count/distance statistics, and (4) calibration under noisy geometry.
Optional orientation/chirality features, confidence-conditioned gating or
contrastive losses are hypotheses to audit and ablate, not newly established
inventions. Negative results can be scientifically useful if the controls are
strong; architectural novelty alone will not make the project competitive.
