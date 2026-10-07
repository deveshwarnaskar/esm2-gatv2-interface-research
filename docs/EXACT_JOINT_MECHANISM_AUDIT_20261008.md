# Exact joint-mechanism prior-art audit — 2026-10-08

**Status: FROZEN AUDIT CHECKPOINT. Novelty claim: NONE.**

This checkpoint continues from `research/assay-interaction-v6-20261007` after the deterministic V6 AbDist result at `3b12442c56f4cf0dc5817a7e6e569963d546f652`. PR #5, PR #6, all prior negative results, exposed historical validation, and the original final holdout remain untouched.

## Question audited

The candidate is **not** "ESM-2 + GATv2", "target-aware 20-AA prediction", "interaction-specific mutation prediction", "multi-target design", or "quality correction". Those broad capabilities are already occupied.

The only remaining hypothesis is the following joint mechanism:

1. fixed canonical binder backbone and fixed design mask;
2. official binder-only ProteinMPNN as structural prior `P0_i(a|B)`;
3. explicit target/interface structure conditioning which emits a per-position, per-amino-acid residual `u_i(a;T,G)`;
4. normalized sequence-design distribution `P_i(a|B,T,G)=softmax(log P0_i(a|B)+u_i(a;T,G))`;
5. experimental supervision of the **target-dependent residue-preference shift** using the same mutation across multiple partner/target contexts;
6. target-independent mutation quality/folding/expression effects explicitly modeled, measured, differenced, or constrained out of `u`;
7. outer evaluation on binder/target family components not used for fitting or model selection.

The double difference / interaction residual itself is standard statistics/epistasis reasoning and is not claimed as a new mathematical idea.

## Exact capability collision matrix

| Prior work | What it already occupies | What remains different from the candidate |
|---|---|---|
| ProteinMPNN / LigandMPNN | fixed-backbone 20-AA inverse folding; structural sequence prior; complex-aware design | not the proposed assay-trained partner-specific residual decomposition |
| Shanker et al., *Science* 2024, "Unsupervised evolution of protein and antibody complexes with a structure-informed language model", DOI `10.1126/science.adk8946` | complex-conditioned ESM-IF scoring of complete single-mutation libraries; experimentally measured antibody binding landscapes across multiple antigens; mutation recommendation | unsupervised likelihood scoring rather than learning a target-differential residual from repeated measured partner assays; no explicit target-independent quality nuisance branch |
| Janusz et al. 2026, "Benchmarking antigen-aware inverse folding methods for antibody design" | antigen/complex-aware IF evaluation on experimental mutation outcomes; direct evidence that IF likelihoods can be compared with measured affinity/DMS | benchmark/evaluation rather than the proposed measured residual training mechanism |
| Layne et al. 2025, target-conditioned inverse folding / PeptideMPNN, DOI `10.1101/2025.10.28.685072` | target-conditioned inverse folding with experimental peptide validation | no verified repeated-mutation × multi-partner quality-disentangled residual training |
| AgForce 2026, arXiv `2605.21610` | antigen-conditioned graph encoder + sequence decoder; explicit attempt to force antigen-dependent sequence distributions | native/design supervision and cycle consistency, not the proposed measured partner-specific residual objective |
| AAMFM 2026, arXiv `2607.20057` | antigen-specific sequence/structure conditioning and preference optimisation | does not establish the exact fixed-backbone `P0 + measured interaction residual` setup audited here |
| ProDualNet 2025, DOI `10.1093/bib/bbaf391` | structure-based dual-target protein sequence design, heterogeneous graphs, optional ESM-2 features, multi-target training and 20-AA sequence generation | supervision is principally sequence/structural recovery; not explicit experimentally measured quality-vs-partner residual learning |
| Odin-Multi 2026, DOI `10.64898/2026.09.08.749745` | a shared binder sequence/logit tensor jointly optimized across multiple on/off-target structures; optional ProteinMPNN/LigandMPNN regularization | AF2/AF3 structural objectives rather than learning the proposed measured per-AA partner residual |
| ProteinGuide 2026, DOI `10.1038/s41587-026-03207-z` | experimentally trained property predictors guiding ProteinMPNN/ESM/diffusion models, including multi-property and on/off-target optimisation | generic property guidance does not by itself impose the proposed identifiable target-dependent residual; must nevertheless be a matched comparator |
| eSIG-Net 2026, DOI `10.1038/s41592-026-03086-x` | interaction-specific single-mutation effects and partner rewiring from sequence embeddings; generalizes across contexts | scalar interaction-effect prediction, not fixed-backbone 20-AA inverse-folding probabilities |
| MutPred-PPI 2026 | AF3 complex graphs + PLM embeddings + graph attention for interaction-specific missense effects; group/unseen-protein evaluation | scalar/binary interaction perturbation prediction, not a normalized 20-AA generator |
| de Kanter et al. 2026 | experimentally separates protein-quality from interaction effects using controls | directly occupies generic quality-vs-interaction decomposition; does not supply the full repeated binder-variant × target-variant cross matrix used by this candidate |
| Bendel et al., *Nature Communications* 2024, DOI `10.1038/s41467-024-53195-4` | **very close estimand collision:** all amino-acid changes in JUN assayed across the human bZIP interaction panel; global thermodynamic model separates mutation effects shared across partners from partner-specific specificity effects | not a target-structure-conditioned inverse-folding generator; nevertheless proves that the quality/global-vs-partner-specific decomposition is not new |
| Weng et al., *Nature* 2024, DOI `10.1038/s41586-023-06954-0` | KRAS mutation effects across six partners plus inferred folding and partner-specific binding free energies | not a 20-AA target-structure-conditioned sequence generator; provides direct measured supervision geometry for the candidate |
| SynFit 2026 | joint learning across six KRAS binding DMS assays; shared/partner-specific functional determinants; stability-related disentanglement | multi-assay fitness prediction/optimisation, not the exact fixed-backbone structural-prior residual generator |
| SimBinder-IF / affinity-guided IF methods | assay/preference-tuned inverse folding or candidate ranking | do not by themselves establish the exact partner-differential residual + family-held-out mechanism, but occupy broad assay-guided IF claims |

## Conservative verdict

### Already done — reject as novelty

- GATv2 or graph attention itself.
- ESM-2 features or 20-AA outputs.
- target/antigen-aware inverse folding.
- fixed-backbone sequence design.
- multi-target / on-target-versus-off-target sequence optimisation.
- interaction-specific mutation-effect prediction.
- using experimental property predictors to guide ProteinMPNN or other generators.
- separating a mutation's global/quality effect from partner-specific interaction effects.
- evaluating IF likelihoods against mutation DMS/affinity outcomes.

### Not verified as an exact published equivalent in this audit

I did **not** verify a prior system that simultaneously implements all of the following: a frozen binder-only structural prior, an explicit target-structure-conditioned **per-AA logit residual**, experimental supervision specifically on partner-dependent mutation residuals after constraining out target-independent mutation quality, normalized fixed-backbone 20-AA generation, and outer generalization where both binder and target family components are unseen.

This is an **absence-of-verified-collision**, not proof of worldwide novelty. The bar is high because Bendel/JUN, KRAS, Shanker/ESM-IF, ProDualNet, ProteinGuide, Odin-Multi, SynFit, eSIG-Net and MutPred-PPI collectively occupy almost every individual ingredient.

## Decision from the collision gate

**PASS ONLY TO A FALSIFIABLE EXPERIMENTAL FREEZE. NOVELTY REMAINS UNPROVEN.**

The project may freeze the smallest joint mechanism for a family-held-out experiment, provided the measured-data eligibility gate supplies enough independent family components. A positive paper claim would require showing that this *joint identifiable mechanism* adds value beyond matched scalar interaction predictors, complex inverse-folding scores, multi-target structure design, and generic assay/property guidance. Failure against those baselines rejects the mechanism even if the implementation is technically new.

## Mandatory baselines/ablations before a contribution claim

1. official binder-only ProteinMPNN;
2. official full-complex ProteinMPNN and LigandMPNN where information-equivalent;
3. Shanker-style complex ESM-IF score where structures are compatible;
4. a scalar target-structure mutation-effect predictor using the same graph/PLM information;
5. a sequence-only multi-assay predictor (SynFit/eSIG-Net-like information class);
6. generic property-guidance over `P0` (ProteinGuide-style information class) where implementable;
7. multi-target inverse-folding/design comparator (ProDualNet/Odin-Multi information class) where runnable;
8. target-blind residual, no-quality-disentanglement, no-residual-centering, target-label-shuffle and target-structure-removal ablations;
9. GATv2 versus a non-attentional/message-passing interchain block, so GATv2 cannot be mistaken for the contribution.

## Highest-value next action

Freeze the measured source/family manifest and the exact architecture/ablation protocol **before** any new training or protected evaluation. Then run only on train-derived/family-disjoint development partitions; the original final holdout remains sealed.