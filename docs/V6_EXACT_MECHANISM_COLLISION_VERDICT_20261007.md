# V6 exact-mechanism collision verdict — 2026-10-07

**Status: `V6_IQDI_NO_GO`; no successor training authorized. Novelty claim: NONE.** This verdict is evaluated after the score-blind V6 family/assay gate and does not use protected validation/final-holdout performance. V5 remains the preserved 0/270 competing-pose failure and is not reopened.

## Decision

The broad IQDI idea is **rejected as a V6 architecture novelty/training candidate**. A binder-only inverse-folding prior plus a target-conditioned per-amino-acid correction, residue gate, measured-affinity/preference training, multistate contrast, target-vs-reference double difference, or protein-quality nuisance branch is not novel by itself. Closest systems already occupy these ingredients and several occupy combinations close to the intended capability.

A still narrower intersection — a fixed-backbone normalized 20-AA binder distribution trained directly on quality-controlled differential interaction measurements across target conditions and confirmed on prospectively unseen binder/target families — was **not proven by this audit to have one exact prior implementation**. That is not evidence of novelty. The frozen V6 paired-data gate independently failed: 24/24 mapped candidates are protected-family tainted and zero clean paired family components remain, versus the predeclared minimum of five. Therefore this narrow hypothesis cannot be trained or family-generalized under V6 even if its exact literature absence were later established.

## Closest capability collisions

| System | Verified relevant capability | Collision with proposed IQDI | V6 role |
| --- | --- | --- | --- |
| ProteinMPNN | Multi-chain backbone inverse folding returns residue AA probabilities/samples; binder-only and full-complex contexts can be compared; original method includes positive/negative weighted state logits for multistate design. | P0/P1 context difference and positive/negative state combination are prior art. | Mandatory binder-only/full-complex baseline. |
| LigandMPNN | Inverse folding with protein-chain context and atom-aware nonprotein context; residue AA design/scores. | Strong equal-task complex inverse-folding comparator; target context is not new. | Mandatory when input/masks compatible. |
| Hsu et al. | Antibody-only versus full antibody–antigen ESM-IF scores evaluated against measured CR9114/CR6261/G6.31 mutational binding. | Measured target-context benefit in inverse folding is already an explicit experimental question. | Mandatory empirical precedent/baseline context. |
| Janusz et al. 2026 | Antigen-aware inverse-folding benchmark on HER2, PD1 and AbDesign measured mutants; about 658 selected AbDesign mutations. | Direct collision with evaluating antigen-aware sequence logits against experimental mutation outcomes; also reports limited antigen use by tested methods. | Mandatory matched-assay precedent. |
| SimBinder-IF | Experimentally guided ESM-IF adaptation using SimPO preferences. Pinned code `2d4e46b020854d035ac4becfb19cc1b4ab82561b` freezes the ESM-IF encoder, trains decoder parameters, concatenates multichain complex coordinates, and scores the conditioned sequence likelihood. | Strong collision with target-conditioned inverse-folder fine-tuning from measured binding preferences. It does not by itself establish the exact quality-controlled two-target differential formulation. | Mandatory assay-trained inverse-folding comparator if runnable. |
| Refold | Base inverse-folder logits plus learned structural correction and residue-wise utility/reliability gate. | Direct collision with frozen P0 + learned per-residue correction/gating. | Reject gate/correction as novelty. |
| AgForce | Antigen-conditioned antibody CDR 20-AA sequence distributions, antigen-gated bottleneck, interface losses/contrastive forcing. | Direct collision with target-responsive per-position AA distributions and residue gating. | Strong architecture collision. |
| ConTact | Predicts antibody–antigen contacts and gates antigen features into design positions with contact-weighted sequence loss. | Direct collision with residue-local target-interface contribution and contact gate. | Strong architecture collision. |
| Odin-Multi | Shared per-position 20-AA binder logits optimized across on/off-target complex contexts; off-target ProteinMPNN preferences are repulsive at interface residues. | Direct collision with target-vs-off-target residue utility and multistate AA preference fields. | Strong exact-task collision. |
| RedNet | Contrasts positive and negative target-conditioned structural contexts during selective binder sequence design. | Direct collision with contrasting target-conditioned sequence logits. | Strong multicontext comparator. |
| de Kanter et al. 2026 | Experimental binder/target mutation study with control binders separating protein-quality from interaction effects. | Protein-quality/interaction decomposition and nuisance correction are not novel. Current raw table is not yet publicly available in the frozen source audit. | Methodological collision; not an executable V6 source today. |
| ADAPT / bH1 | Solved VEGF/HER2 complexes were used for fixed-backbone residue scanning and target-specific differential energetic selection; selected variants were experimentally tested. | Historical direct collision with broad target-specific per-residue amino-acid utility. The AB-Bind bH1 panel is not independent novelty evidence. | Reject first-target-specific-residue-utility claim. |
| AlphaBind | Measured-affinity-trained target-conditioned scalar predictor plus sequence proposal/optimization with wet-lab improved binders. | Practical collision with experimental target-aware affinity-guided sequence engineering, though not the same normalized fixed-backbone 20-AA output. | Functional optimization comparator. |
| Proteina-Complexa / related target-conditioned generators | Target atomistic context conditions binder sequence/structure generation with experimental target-specific validation. | Broad target-conditioned sequence generation and atom-level interface attention are established. | Context comparator, not necessarily equal-information baseline. |

## SimBinder-IF code-level note

The pinned repository `MSBMI-SAFE/SimBinder-IF@2d4e46b020854d035ac4becfb19cc1b4ab82561b` was inspected directly. Its training code loads pretrained `esm_if1_gvp4_t16_142M_UR50`, freezes encoder parameters, trains decoder parameters, concatenates multichain coordinates through ESM-IF multichain utilities, and constructs preference pairs from measured binding differences. This closes the generic claim that "experimentally guided target-conditioned inverse folding" is new. It does not prove an exact precedent for a quality-controlled, paired-target, family-generalized differential 20-AA generator.

## Data gate controls the V6 architecture decision

The frozen V6 family screen contains 24 source-mapped measured-assay candidates, 3,875 protected anchor sequences and 2,047 protected PDB IDs. It ran 127,875 candidate-anchor checks and 91,883 local sequence alignments under the frozen BLOSUM62 whole-chain/domain rules. Result: **24/24 tainted, 0 clean records, 0 clean transitive components, and 0 clean paired components**. The paired route required at least five independent systems and at least three independent confirmation components.

The three AB-Bind metadata-paired systems and their 51 mutation keys were scored only after their source/family freeze in the parallel diagnostic. Those ProteinMPNN values are descriptive because all three systems are protected-family tainted here, there is no measured protein-quality control, and the bH1 system is historically ADAPT-selected. They cannot rescue the failed family gate.

## Consequence

1. Do **not** train IQDI/APUIF/CIGAT or any new target-residual/gated successor under V6.
2. Do **not** reinterpret AbAgym antigen-escape screens, Anthropic whole-design outcomes, V5 no-contact poses, or protected AB-Bind/AbDesign systems as independent paired supervision.
3. Continue with the predeclared fallback: freeze and reproduce the strongest defensible **measured single-target mutation benchmark**, explicitly labeled descriptive/overlap-contaminated when protected-family independence is unavailable.
4. Preserve separate outcomes: mutation-assay score, inverse-folding likelihood, binder-only score, complex score, structure/model confidence, and any expression/quality measurement. Do not rename one as another.
5. Any later successor requires a newly frozen eligible source/family gate and another exact-collision audit before training.

### Decision log

**FACTS:** broad target-conditioned sequence design, P0+correction/gating, multistate target contrast, measured preference fine-tuning, and quality decomposition all have close prior art; V6 has zero clean paired family components after the frozen protected-family screen.

**FAILURES:** the paired target-condition route cannot support V6 architecture training or family-generalization claims; no exact prior-art absence has been proved for the narrowest possible joint formulation.

**HYPOTHESIS:** target geometry may still improve measured single-target mutation decisions beyond matched binder-only/full-complex baselines on a carefully labeled benchmark.

**NOVELTY CLAIMS:** NONE.
