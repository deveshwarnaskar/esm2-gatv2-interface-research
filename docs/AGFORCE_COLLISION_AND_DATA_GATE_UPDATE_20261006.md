# 2026-10-06 collision update: AgForce, and the failed independent pose gate

## Status and decision

**No novel sequence-design architecture is selected.** The external data branch's prospective CAPRI T050 screen at commit [8926562](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/commit/8926562d6b16bf8e358875c2b6eca9a13b1895d9) found **zero of 357** physically eligible source-derived, contact-retaining competing poses under its frozen [gate](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/blob/research/independent-binder-baselines-20261006/docs/EXTERNAL_T050_POSE_GATE_20261006.md). Six reached heavy-atom checks and all six had severe clashes. The target and binder native backbones were fixed by rigid transfer; the no-contact translation remained a dissociation control. Do not relax the gate, reselect the near misses, or treat native NLL as the intended contrast. This is a failed *data gate*, not a model result.

## Additional exact-mechanism collision: AgForce

Primary source: [Ahmed and Patterson, AgForce, arXiv:2605.21610v2, August 2026](https://arxiv.org/html/2605.21610v2), especially Sections 3–5 and Appendix A.5; [source repository](https://github.com/mansoor181/ag-force).

| Capability | AgForce evidence | Consequence here |
| --- | --- | --- |
| Input/output | Antigen structure and epitope, antibody framework; generates CDR amino acids and backbone coordinates, with residue-level 20-AA distributions. | Antigen-conditioned sequence design and residue probabilities are established. Its main task is CDR sequence–structure co-design, rather than our proposed fixed candidate binder backbone task. |
| Geometry/fusion | Heterogeneous graph with four backbone atoms/residue, ten edge types, distance/orientation features, EGNN, virtual nodes, hyperbolic cross-attention. | Structural graph, interface geometry, cross-attention, and a gated antigen path cannot be claimed as novel. |
| Conditioning mechanism | Framework dropout, an antigen-gated bottleneck on CDR features, and InfoNCE classification **through the sequence-head softmax probabilities** against pooled antigen embeddings. | A residue-level target effect, gate, anti-shortcut training, and output-level contrastive target dependence are direct collisions with broad P0+P1-style claims. |
| Objective/evaluation | Sequence mixture/Potts head, annealed multiple-choice learning, structural/interface losses. ChiMERa-Bench 2,922 complexes with an antigen-fold split of 2338/292/292, plus temporal and epitope-group splits; recovery, perplexity, RMSD and DockQ-like pose quality. | Diversity and family-aware sequence/geometry testing also exist. Reported DockQ is geometry quality, **not measured binding success**. |
| Remaining specific test | The inspected task, objectives, and reported antigen-conditioning analysis do not establish the controlled experiment that holds target sequence/structure, binder sequence/backbone, and design positions identical while changing only to a contact-retaining, clash-free alternative pose, then compares amino-acid distributions and design utility. | This is a **possible experimental gap**, not proof of a new architecture. Check the entire paper/code and other close methods again before any mechanism claim. |

AgForce explicitly identifies the conditional mutual-information budget for the amino-acid distribution given antibody context and antigen, and observes that greedy sequence recovery can conceal conditioning. Therefore do **not** state that this information decomposition, target sensitivity, anti-shortcut training, or output distribution conditioning is original to this project. The inspected paper does not mention a pose intervention; absence of a term alone is not proof of absence across its code or the broader literature.

## New public resource triage, not eligibility clearance

- [DeepRank-Ab Zenodo 17911452](https://zenodo.org/records/17911452) publishes reference complexes (96.4 MB) and antibody–antigen docking pose archives (18.1 GB balanced and 14.2 GB upsampled). It is a candidate **source of independently generated poses**. Structural mapping, backbone invariance, family exclusion, same-position contacts, clashes, and retained-pose counts are unknown.
- [AF3-AQA dataset](https://huggingface.co/datasets/af3-aqa/af3-aqa) reports 391 antibody–antigen case pairs, 100/1000 predicted decoys/case, raw per-case task1 archives around 55 MB. It is optimized for docking ranking; AF3 decoys can change the binder backbone, so a same-backbone test requires an explicitly derived rigid-pose transfer and full physical gate. Its time/cluster split is specific to its own training distribution, not automatic exclusion from our historical complexes.
- [PeptideArena](https://github.com/ProteinQure/peptidearena) contains 353 target–peptide complex backbone templates over 12 targets, deliberately without native peptide sequences or binding measurements. It can benchmark refold self-consistency of designed sequences but **cannot** supply native-residue NLL or experimental success and is a different binder modality.

## Next bounded decision

1. Keep external T050 failure immutable. Screen **metadata and a small predeclared subset** of a new independent source (DeepRank-Ab reference + poses, or other accessible native/backbone docking set) for source/family independence first. Freeze source IDs, design positions, pose criteria, and sequence-score-blind model order before pose or model scoring.
2. Accept a new cohort only with multiple independent target families and verified same-backbone, contact-retaining, clash-free wrong poses; preserve every rejected case. An independent rigid-body decoy generator around native coordinates would be a *derived negative source* and requires its own predeclared sampling/physical gate, not retrospective repair of T050.
3. If eligible data exist, run matched binder-only and full-complex ProteinMPNN/LigandMPNN and stronger relevant antigen-aware models on identical positions. Assess per-position distribution changes, physically meaningful native/alternative contrasts, confidence intervals clustered by family, and design/refold or experimental endpoints. If established methods already cover the contrast, reject the architecture idea.
4. Do a second exact collision audit on any formal proposed mechanism before expensive training. Preserve original validation/final holdout for the frozen final protocol.

### Decision log

- **Facts:** T050 gate 0/357; AgForce implements antigen-gated, output-level antigen-conditioned amino-acid generation and evaluates unseen antigen folds.
- **Failure:** independent same-backbone competing-pose cohort remains unavailable.
- **Hypothesis:** pose-conditioned *distribution utility* under a fixed binder backbone may expose a capability beyond current target-conditioned design; requires feasible data and matched baselines.
- **Novelty claim:** **none**.

## Further exact collision: ConTact (checked after the first checkpoint)

Primary source: [Ahmed et al., ConTact, arXiv:2605.21600v3, August 2026](https://arxiv.org/html/2605.21600v3), Sections 2–5 and Appendix; [code](https://github.com/mansoor181/ConTact).

ConTact explicitly separates *which CDR positions contact the antigen* from *which amino acid to design there*. It uses a heterogeneous four-backbone-atom graph and EGNN, predicts contacts from complementarity features, injects antigen information into the sequence head through a **per-position predicted-contact gate**, uses distance-biased cross-attention and a contact-weighted sequence cross-entropy. Its task is CDR sequence–structure co-design given antigen, epitope and framework, tested on ChiMERa-Bench with antigen-fold, temporal and epitope-group splits and structural/interface scores. It discusses MaSIF-seed and ProteinMPNN as earlier predict-then-design precedents.

**Collision verdict:** a residue-level interface/contact contribution, target-gated injection, geometry-aware attention, and contact-weighted inverse-folding objective are already implemented. Do not present those components, alone or combined generically with ESM-2, as this project's novel architecture. The fixed candidate binder backbone and controlled same-sequence, same-backbone, contact-retaining **alternative target pose** distribution/design-utility test remain a possible narrower capability question. Neither paper's inspected task/report establishes that intervention; that observation requires a fuller code/method audit and an actual eligible independent cohort, and is **not a novelty finding**. The T050 gate failure still stands.
