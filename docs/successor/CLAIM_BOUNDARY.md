# Claim Boundary for the Novelty-First Successor

This file is intentionally conservative. It exists to prevent later README, CV, proposal or paper text from overstating what was actually invented.

## Not novel / not claimable as our contribution

The following are established or too broadly occupied to claim as novelty:

- ESM-2 or another protein language model;
- adding supplied 3-D structure to a PLM;
- GNN/GAT/GATv2 message passing on protein structures;
- residue graphs, RBF distances, local frames or equivariant geometry;
- masked native-residue reconstruction;
- generic inverse folding;
- multichain/complex inverse folding;
- target/antigen-conditioned sequence design in broad form;
- native-versus-decoy pose classification/ranking;
- DockQ/CAPRI pose-quality measurement;
- generic structural confidence or reliability gating;
- residue-level attention/similarity by itself;
- RFdiffusion backbone generation;
- ProteinMPNN-style structural encoding.

## Candidate contribution boundary

Only if the final collision audit and experiments support it, the candidate contribution is:

> Explicitly decomposing binder-only sequence constraints from the incremental residue-level sequence-design contribution of a specific target interface, learning that contribution under matched same-complex physical pose interventions, and using the learned contribution in target-conditioned binder sequence generation.

This is a **candidate** contribution, not an established novelty statement.

## Required evidence before using the word "novel"

All must hold:

1. full-text comparison against the closest primary systems finds no equivalent mechanism;
2. ProteinMPNN/LM-Design/closest complex inverse-folding baselines are tested on matched binder-only/native-pose/wrong-pose interventions;
3. the proposed model shows a nontrivial positive `U(G+) - U(G-)` effect on prospectively separated families;
4. the effect does not reduce to ordinary docking quality, target-sequence leakage, interface size/contact count or decoy-generator artifacts;
5. the counterfactual component adds value beyond the same architecture without `L_CF`;
6. the result survives an unseen decoy source or established external pose set;
7. no original sealed holdout was used for model selection.

## Language allowed before that point

Use:

- "candidate successor mechanism";
- "novelty-first hypothesis";
- "interventional target-use benchmark";
- "we test whether...";
- "we did not identify an equivalent method in the current audit."

Do not use:

- "first";
- "unique";
- "groundbreaking";
- "state of the art";
- "novel architecture" as a fact;
- "validated binder designer";
- "binding improvement" from masked NLL alone.
