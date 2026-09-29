# CIGAT-ESM2 novelty audit

Checked 2026-09-21; close prior art rechecked 2026-09-29. Canonical specification: [ARCHITECTURE.md](../ARCHITECTURE.md).
This is a bounded primary-source search, not a proof of priority. No first-ever,
publication-readiness, hiring or biological-improvement claim is supported.

## Verdict

**Current architectural verdict: no demonstrated original architecture.** The
implemented method is a sensible, testable integration, but the zero-gated
cross-chain GATv2 residual inside frozen ESM-2 is not presently defensible as a
first-of-kind mechanism. The paired correct/wrong-geometry trust objective is a
proposed later stage, not implemented or validated. We should not make this the
sole paper claim before the Stage C result and a fresh exact-mechanism audit.

The stack is substantially composed of existing ideas. Structural adapters,
internal PLM interventions, gated residuals, cross-chain conditioning, inverse
folding and contrastive/decoy learning all have prior art. **LOGICA is an especially
important additional comparison:** native-token-head-preserving context adapters
and contrastive logit-space learning already exist. Refold also undermines any
claim to invent a utility gate for unreliable structural information.
DR-GATv2 combines ESM-2 features and GATv2 for a protein interface-site
prediction task. Therefore even the *pair of named components* is established;
the task, intervention location and controlled geometry question must be stated
precisely to distinguish this project.

The narrower candidate is a controlled empirical protocol: identical sequences
and masked positions, explicit asymmetric target-to-binder invariant geometry,
correct versus carefully matched wrong complex poses, and a frozen ESM-2
intervention evaluated by native residue utility under geometry shift. We did not
verify an exact full match in this bounded search. That absence does not make the
combination first-ever or scientifically important without results.

The baseline cancels from the paired margin:

`U(G+) - U(G-) = log p_theta(a|G+) - log p_theta(a|G-)`.

Thus subtracting vanilla ESM-2 does **not** create a novel training loss. Its value
is an interpretable evaluation reference. A positive margin does not guarantee
that correct geometry helps over ESM-2 or that wrong geometry does no harm. Those
must be measured separately. Current pilot results establish neither improvement
nor a GATv2-specific advantage.

## Primary-source comparison

| Work | Original source / code to read | Overlap and remaining boundary |
|---|---|---|
| LM-Design (2023) | [paper](https://proceedings.mlr.press/v202/zheng23a.html), [ByProt](https://github.com/BytedProtein/ByProt) | Structural adapters turn PLMs into sequence designers, including complexes. Internal structure-conditioned design is established. Our matched geometry intervention protocol is narrower. |
| PST (2024) | [paper](https://arxiv.org/abs/2401.14819), [code](https://github.com/BorgwardtLab/PST) | Structural GNN information alters ESM attention Q/K/V. Our between-block asymmetric residual differs in implementation, not in inventing internal structural fusion. |
| MULAN (2025) | [paper](https://doi.org/10.1093/bioadv/vbaf117), [code](https://github.com/DFrolova/MULAN) | Angle-based structure adapter on ESM-2. Lightweight structural adaptation and invariant angles are prior art. |
| SPURS (2025/2026 volume) | [paper](https://www.nature.com/articles/s41467-025-67609-4), [code](https://github.com/luo-group/SPURS) | Inserts a structural adapter after an internal layer of frozen ESM-2, then uses later ESM-2 layers. Its stability endpoint differs, but internal frozen-ESM-2 structural injection is established. |
| proseLM (2024 preprint) | [author preprint](https://www.biorxiv.org/content/10.1101/2024.08.03.606485v1), [author repository](https://github.com/Profluent-AI/proseLM-public) | Adapts protein language models for structure-conditioned sequence design, including native-residue recovery. The available abstract does not establish identical cross-interface GATv2 or paired wrong-geometry training; it is nonetheless close task-level prior art. |
| ProSST (2024) | [paper](https://proceedings.neurips.cc/paper_files/paper/2024/file/3ed57b293db0aab7cc30c44f45262348-Paper-Conference.pdf), [code](https://github.com/openmedlab/ProSST) | Quantized structure tokens and disentangled sequence/structure attention. Our graph uses continuous pair geometry. |
| MINT (2026) | [paper](https://www.nature.com/articles/s41467-025-67971-3), [code](https://github.com/VarunUllanat/mint) | Cross-chain protein language modeling. Interacting partners conditioning sequence representations is established. |
| PepMLM (2025) | [paper](https://doi.org/10.1038/s41587-025-02761-2), [code](https://github.com/programmablebio/pepmlm) | Target-sequence-conditioned masked peptide generation. CIGAT adds explicit geometry; target-conditioned reconstruction itself is established. |
| ProteinMPNN (2022) | [paper](https://doi.org/10.1126/science.add2187), [code](https://github.com/dauparas/ProteinMPNN) | Backbone-conditioned multichain sequence design. Essential task-level baseline; input geometry is richer than CIGAT's sparse cross-interface graph. |
| LigandMPNN | [official code/paper links](https://github.com/dauparas/LigandMPNN) | Rich environmental atomic context for sequence design. Environmental conditioning is not our novelty. |
| ESM-IF1 (2022) | [official ESM repository](https://github.com/facebookresearch/esm), [paper](https://proceedings.mlr.press/v162/hsu22a.html) | Inverse folding, including multichain structure context. Different model family; no claim CIGAT replaces it. The examples subpage failed to reopen in this pass; root documentation remains available. |
| SurfDesign (2026) | [preprint](https://arxiv.org/abs/2606.07567), [code](https://github.com/smiles724/SurfDesign) | Surface geometry, equivariant messages and structural adapters fused into PLMs. Strong close design prior art, not merely representation learning. |
| EvoStruct (May 2026) | [preprint](https://arxiv.org/abs/2605.21485) | PLM plus equivariant structural context through cross-attention for CDR design, with progressive unfreezing. Official runnable repository was not established in this audit. |
| Refold (March 2026) | [preprint](https://arxiv.org/abs/2603.14350) | Structural-neighbor priors fused with inverse-folding predictions; Dynamic Utility Gate suppresses untrustworthy priors. Utility-aware gating is not a defensible novelty claim. |
| RedNet (2026) | [author repository](https://github.com/zw2x/rednet_public) | Target-aware binder redesign and selectivity evaluation. Contrastive selectivity is related but changes partner/context rather than only matched geometry. |
| LOGICA (June 2026) | [preprint](https://arxiv.org/abs/2606.18703), [full text](https://arxiv.org/html/2606.18703v1) | Gated contextual adapters preserve native token heads; contrastive learning uses output likelihoods. A close conceptual precedent. We have not independently reproduced it or verified the exact same geometry-controlled protocol. |
| ContrastQA | [author repository](https://github.com/Cao-Labs/ContrastQA) | DockQ-label-guided contrastive graph learning for complex quality. Same-target decoy discrimination is established; CIGAT's endpoint is amino-acid prediction utility. |
| DProQ | [paper](https://arxiv.org/abs/2205.10627) | Gated graph transformers for complex quality assessment. A geometry-quality classifier is not a new research task. |
| ESM-GearNet | [paper](https://arxiv.org/abs/2303.06275), [code](https://github.com/DeepGraphLearning/ESM-GearNet) | Systematic sequence/structure fusion with ESM and structural encoders. Broad PLM+GNN novelty is untenable. |
| DR-GATv2 (2026) | [publisher article](https://iieta.org/journals/isi/paper/10.18280/isi.310615) | Uses ESM-2 residue embeddings, structural descriptors and residual GATv2 to classify protein interaction sites. This is substantial overlap in components, but predicts interface labels rather than masked binder amino acids from an intervened frozen ESM-2, and does not establish the same paired correct/wrong-pose test. No official code was established in this audit. |

## Search record and limits

Queries included `MULAN SurfDesign ESM2 structural adapter github`, `EvoStruct Refold
protein inverse folding Dynamic Utility Gate`, `2026 counterfactual geometry protein
language model interface decoys GATv2`, `counterfactual geometry protein interface
language model`, `ContrastQA protein github original`, `LOGICA protein complex
quality assessment github`, and `RedNet binder redesign 2026 github`. Primary
repositories, proceedings and arXiv pages in the table were inspected. GitHub
connector fetched official PINDER and ProteinMPNN source and commit identities.

A Life Sciences Literature PubMed search for `(protein language model) AND
(structural adapter OR counterfactual OR contrastive geometry)` returned ten
records; summaries included MULAN (PMID 40989496) and unrelated articles. This
search is not comprehensive and metadata is not proof of technical overlap.
The DR-GATv2 publisher article was reopened and inspected on 2026-09-28;
SPURS methods and the proseLM author abstract/repository were rechecked on
2026-09-29. These are preliminary mechanism comparisons; the predeclared Stage C
diagnosis and subsequent exact-mechanism search remain outstanding.
The ESM inverse-folding subpage failed in the earlier pass. Search results and
opaque model names were not used to invent an original repository.
Private or unreleased work cannot be ruled out.

## What would make the contribution substantive

Lock homology/interface-separated data and masks; show a meaningful clean-geometry
improvement over ESM-2 and information-matched mean/GAT controls. Establish that
correct geometry beats plausible wrong poses after matching graph density and
distance statistics. Compare ordinary MLM, corruption augmentation and paired
margin training. Evaluate held-out negative-generation mechanisms and independent
geometry sources. Report failures and uncertainty by family, not only pooled
residues. Include real external baselines with their conditioning differences.

For now use: **We investigate geometry utility under controlled interface
interventions in a frozen protein language model.** Do not use: first-ever ESM2
GATv2, novel contrastive loss solely because of base subtraction, better than ESMC,
proven binder design, or experimental affinity improvement.

## Continuation recheck

On 2026-09-21, repeated searches for counterfactual protein geometry/ESM work,
LOGICA and Refold. Primary arXiv records reconfirm the close precedents above;
no exact full matched-pose formulation was established by the bounded search.
Optional N/CA/C frames are now executable engineering, but do not strengthen a
novelty claim by themselves. The main paired-decoy hypothesis remains untested.
