# Exact-mechanism prior-art check, 1 October 2026

This check updates the 30 September audit for the phase actually being tested.
It makes **no architectural novelty claim**.

## Mechanism and endpoint under test

The frozen ESM-2 8M checkpoint encodes the already masked binder. A gated
GATv2 intrachain message, built from binder Cα neighbors within 8 Å and RBF
distance features, changes the binder states after ESM layer 3. The remaining
original ESM layers and tied token head produce masked native-residue logits.
The target-sequence-wide comparator adds pooled target sequence states through
a gated message; the native intrachain candidate does not use a target pose.
The matched source-cycle control retrains the same intrachain capacity and
schedule while assigning graph source states to different residue identities.
It preserves receiving degrees and each distance feature but can create self
edges and is not a physical pose or docking decoy. This phase measures
canonical-20 masked native reconstruction on post-release PDB complexes,
not binding affinity, design success, or pose discrimination.

| Primary work | Actual overlap | Why it matters for this phase |
|---|---|---|
| [Brody et al., GATv2, ICLR 2022](https://arxiv.org/abs/2105.14491) and [official code](https://github.com/tech-srl/how_attentive_are_gats) | Receiver-dependent graph attention. | The operator is established prior art. |
| [Lin et al., ESM-2/ESMFold](https://doi.org/10.1126/science.ade2574) and [official ESM code](https://github.com/facebookresearch/esm) | Protein LM representations, pretrained token head and 8M checkpoint. | The backbone and token predictor are established. The supplied preprint was inspected as well. |
| [Zheng et al., LM-Design, ICML 2023](https://proceedings.mlr.press/v202/zheng23a.html) | Structural adaptation of a protein LM to sequence design, including protein complexes. | Inserting a structural adapter into a protein LM to improve native recovery is established. |
| [Hartout, Chen et al., Protein Structure Transformer, Bioinformatics 2025](https://doi.org/10.1093/bioinformatics/btaf582) and [official code](https://github.com/BorgwardtLab/PST) | ESM-2 **including the 8M variant** receives an 8 Å intrachain graph extractor in attention blocks and further masked-language-model training. A frozen-backbone option trains just the structural modules; PST uses GIN and can omit distance attributes. | The especially close mechanism of frozen 8M ESM-2 with intrachain structure and a masked-token objective is prior art; changing insertion layer, graph operator or RBF features alone cannot establish novelty. |
| [Tan et al., SES-Adapter, JCIM 2024](https://doi.org/10.1021/acs.jcim.4c00689) and [official code](https://github.com/tyang816/ses-adapter) | Efficient fusion of structural sequence embeddings and protein language representations for downstream tasks. | Small structure-aware PLM adapters are established beyond one implementation. |
| [Ash et al., GAN-PLM, bioRxiv 2025](https://doi.org/10.1101/2025.11.04.686550) | An 8 Å protein interface graph attention network with ESM-2-derived residue features predicts functional binding variants of RBD/ACE2. | The combination of ESM-2 representations, local interface geometry and graph attention has been used for an actual binding-related endpoint; its supervised classifier differs from this masked-token head. |
| [Meta ESM-IF1 official implementation](https://github.com/facebookresearch/esm/blob/main/examples/inverse_folding/README.md) | Backbone-conditioned sequence prediction on multichain complexes. | Whole-complex inverse folding is a serious external comparator, but its generative factorization and training data differ from fixed 15% masked ESM-2 reconstruction. |
| [Dauparas et al., ProteinMPNN official implementation](https://github.com/dauparas/ProteinMPNN) | Protein-backbone graph conditioning for sequence design. | A strong structural baseline exists; normalize the native-residue scoring task and disclose its larger/different inputs before comparing. |
| [SPURS, Nature Communications 2026](https://www.nature.com/articles/s41467-025-67609-4) | ProteinMPNN structural features inserted into frozen ESM-2. | Frozen ESM-2 structural fusion is already established, though the endpoint is mutational stability. |
| [PepMLM, Nature Biotechnology](https://doi.org/10.1038/s41587-025-02761-2) | Target-sequence-conditioned ESM-2 masked binder prediction. | Target-conditioned binder reconstruction is prior art; the current sequence comparator is an ablation, not an invention. |

The earlier [full audit](EXACT_MECHANISM_PRIOR_ART_20260930.md) also covers
LigandMPNN, SurfDesign, EvoStruct, LOGICA, RIGA-Fold*, Refold, RedNet and
DR-GATv2 with their distinct inputs and tasks. The two user-supplied PDFs
were rechecked for GATv2's dynamic attention and ESM-2's source model.
This 1 October update specifically searched for masked ESM-2 graph integration,
lightweight structural adapters and interface graph attention, which surfaced
PST, SES-Adapter and GAN-PLM in addition to the earlier audit. Source review
was bounded to these primary papers and official implementations;
it cannot prove the absence of a more exact prior implementation.

## Decision rule

The prior three-seed source-cycle comparison on reused development families
showed native-minus-control NLL −0.001752 with interval [−0.015342,
0.015059], so it does not establish use of residue-specific fold geometry.
Independent data may confirm or weaken the effect. Even a positive masked
native-residue result would not by itself establish pose utility, binding
benefit, or a new architectural mechanism. Those require separately controlled
physical poses and appropriate experimental or functional endpoints.
