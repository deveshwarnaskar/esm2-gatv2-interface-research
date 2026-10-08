# V10 target-conditioned pairwise-coupling collision audit — 2026-10-08

**Status: REJECTED AS THE NEXT ARCHITECTURE NOVELTY ROUTE. Novelty claim: NONE. No training performed.**

This audit follows the V9 transport/partial-identification rejection and asks whether moving from independent per-position logits to a target-conditioned sequence-level Potts/coupling field supplies a genuinely new architectural mechanism.

## Candidate examined

The candidate sequence energy would have had the form

`E(s | B,T) = E0(s | B) + sum_i u_i(s_i;T,G) + sum_(i,j) J_ij(s_i,s_j;T,G)`,

where `E0/P0` is a binder-fold prior, `u` is a target-conditioned single-site field and `J` is a target-conditioned pairwise coupling intended to capture interaction-specific epistasis. Measured combinatorial mutations, where available, would supervise the target-specific coupling rather than only native sequence recovery.

The architecture would return a normalized sequence distribution (or sampled sequences) rather than only independent residue scores.

## Direct architecture collisions

### Caliby / ChromaDesign-family Potts decoders

Caliby (Shuai et al., 2025/2026) is explicitly a structure-conditioned protein sequence designer whose neural network outputs a Potts model. Its sequence probability contains sitewise fields `h_i` and pairwise amino-acid couplings `J_ij`; it samples from that sequence-level Potts energy. Caliby can condition on structural ensembles and its interface-capable checkpoint was trained on monomers and interfaces. Its public implementation exposes Potts parameters and supports visible/design chains.

This is a direct collision with claiming `structure-conditioned pairwise amino-acid couplings for sequence design` as new. Earlier ChromaDesign and TERMinator-related Potts decoders further weaken any first-architecture claim.

### AgForce

AgForce (2026) is antigen-conditioned antibody design. Its sequence decoder includes a mixture-density sequence head with **Potts-like pairwise coupling**, while target/antigen information is forced through gated/cross-attention mechanisms and antigen-cycle objectives. Therefore `target/antigen-conditioned pairwise residue coupling inside a categorical sequence generator` is already an explicit architecture direction.

### Structure-conditioned amino-acid coupling potentials

Holland et al. (Protein Science 2022, DOI `10.1002/pro.4280`) directly model pairwise amino-acid preferences conditioned on interacting backbone-fragment geometry and show correspondence with experimentally determined coupling energies. Potts/contact-potential methods for protein complexes are older still.

Thus neither pairwise coupling nor conditioning those couplings on local structure/interface geometry is a new operator.

## Measured-epistasis collision

Changing the supervision from native sequence to measured combinatorial phenotypes does not rescue an architecture claim by itself:

- MoCHI is explicitly a flexible mechanistic framework for fitting nonlinear, epistatic genotype-to-phenotype maps with multiple measured phenotypes, including abundance/folding and partner-specific binding.
- Modern epistasis-aware protein fitness models explicitly model non-additive multi-mutation effects using sequence and structure.
- Deep-mutational-scan and Potts/global-epistasis literature has long treated pairwise/nonadditive mutation effects.

The bounded audit did not verify one paper with the exact full composition `binder-only ProteinMPNN prior + target-conditioned Potts correction + quality-controlled cross-partner measured epistasis + unseen binder/target family generalization`. But the architecture is a straightforward composition of mechanisms now directly occupied on both the generative and experimental-supervision sides. An exact acronym-level absence is not sufficient.

## Data/testability problem

The project's strongest family-separated V7 IntAct cohort is dominated by single-substitution qualitative interaction-change labels, not dense combinatorial mutation matrices per target context. The PDZ comparative data provide dense pairwise/higher-order information but remain one broad homologous family and their inferred energetic traits are MoCHI-derived. The publicly verified sources therefore cannot support the required multi-family target-specific `J_ij` experiment without changing the claim or inventing supervision.

Adding a large pairwise parameter field would consequently make identifiability **worse**, not better, under the current measured data.

## Decision

**Reject V10 pairwise target-conditioned Potts correction as the next novel architecture candidate. Do not train it.**

What is already done:
- structure-conditioned Potts sequence generation;
- pairwise AA couplings conditioned on backbone geometry;
- antigen-conditioned sequence heads with Potts-like coupling;
- measured epistasis and multimodal folding/binding models.

What is not proved:
- no universal proof that every possible target-specific coupling parameterization has appeared;
- no family-generalized experimental benefit of such a model in this project;
- no data geometry sufficient to identify a large target-specific coupling field across independent families.

## Consequence for architecture search

The project has now tested the main obvious expansions of the original `P0 + u` idea — quality decomposition, relative target comparisons, hard nuisance constraints, transport/simplex reformulations, set-valued ordinal outputs, and higher-order pairwise sequence couplings — without obtaining a defensible architecture novelty claim.

The next step should not increase neural complexity again. Before any further training, perform a final **claim-level frontier audit** asking whether the publishable contribution should be reframed from “new architecture” to a new experimentally anchored benchmark/protocol for same-mutation cross-partner sequence decisions. If an architecture is still required, any new candidate must be derived from a clearly stated unresolved scientific invariance/identifiability problem rather than by adding another standard decoder block.
