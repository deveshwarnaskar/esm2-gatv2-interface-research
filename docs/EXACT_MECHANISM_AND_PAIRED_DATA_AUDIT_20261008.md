# Exact-mechanism and paired-data audit — 2026-10-08

**Status: CURRENT BROAD CANDIDATE REJECTED AS A NOVELTY CLAIM. NEXT NARROWER MECHANISM: UNPROVEN RESEARCH HYPOTHESIS. Novelty claim: NONE. Original final holdout: SEALED.**

This checkpoint continues V6 without reopening PR #5, PR #6, the V5 LightDock competing-pose gate, the failed V6 paired-family gate, the exposed validation split, or the original final holdout. It treats the repository checkpoints and frozen protocols as authoritative.

## Candidate audited

The audited candidate is the fixed-backbone sequence mechanism in which official binder-only ProteinMPNN supplies a structural prior `P0(a_i | B)`, a target/interface network supplies a target-dependent correction `u_i(a; T,G)`, and the final categorical distribution is

`P(a_i | B,T,G) = softmax(log P0_i(a|B) + u_i(a;T,G))`.

The proposed scientific supervision would compare the same amino-acid substitution across target contexts, while attempting to separate generic protein-quality effects (folding/expression/stability) from pair-specific interaction effects. ESM-2 8M, if used, is sequence context/control only. Codon/nucleotide modeling is not part of this candidate.

## Conservative exact-mechanism verdict

**REJECT the broad candidate as a defensible architecture-novelty claim.**

This is not a component-name rejection. The joint scientific mechanism is already substantially occupied by prior work:

- **ProteinMPNN (Dauparas et al., Science 2022)** already performs multistate design by predicting per-state amino-acid logits and linearly combining them with positive or negative coefficients. Therefore state/target-dependent logit correction is not itself new.
- **Hie et al., Cell Systems 2024, “Inverse folding of protein complexes with a structure-informed language model enables unsupervised antibody evolution”** conditions inverse folding on protein-complex structure and experimentally improves antibodies against original/escape target contexts. Therefore target-aware complex inverse folding plus mutation selection is not new.
- **Boltzmann-Aligned Inverse Folding (Jiao et al., ICLR 2025)** aligns inverse-folding likelihoods to measured PPI mutation effects and includes a reference/pretrained inverse-folding distribution. Therefore “inverse-folding prior + assay-guided correction” is not new in generic form.
- **Bendel et al., Nature Communications 2024, “The genetic architecture of protein interaction affinity and specificity”** measures the same JUN mutations across 54 bZIP partners and fits a global thermodynamic model in which shared/global mutation effects are separated from partner-specific residual effects. Therefore “same mutation across targets to separate generic from partner-specific effects” is not new.
- **MoCHI / doubledeepPCA (Faure et al., Genome Biology 2024)** jointly models abundance/folding and binding phenotypes; KRAS mutations were measured for abundance and binding to six partners, allowing shared folding effects to be separated from partner-specific binding effects. Therefore quality-versus-interaction decomposition with multiple partners is not new.
- **Data-driven design of orthogonal PPIs (Liu et al., 2022)** explicitly factorizes intraprotein and interprotein energetic terms and uses them for sequence design. Therefore intra-protein quality versus inter-protein interaction factorization is not new.
- **de Kanter et al., bioRxiv 2026, “Effects of protein interface mutations on protein quality and affinity”** directly separates protein-quality from protein-interaction effects using control VHHs and a large mutational affinity dataset. This is an especially direct collision with the proposed scientific motivation.
- **RESP2** trains a paired antibody/antigen model from mutation libraries screened against multiple antigens and performs multi-target optimization. Therefore multi-target mutation supervision is not new.
- **Odin-Multi (2026)** jointly optimizes the same binder sequence across on-target and off-target complexes and exposes ProteinMPNN/LigandMPNN sequence-structure regularization terms. Therefore explicit on/off-target multi-context sequence pressure is not new.
- **Gauge fixing for sequence-function relationships (2024/2025)** establishes zero-sum and related gauges for protein sequence-function models. A zero-mean categorical correction is not a novelty claim by itself.

There is also a simple algebraic collision: defining `u = log P_complex - log P_binder` makes `softmax(log P_binder + u)` exactly the complex-conditioned distribution. Thus the additive correction parameterization alone cannot distinguish a new mechanism from already-established target-conditioned inverse folding.

**Decision:** the current broad candidate may still be a useful engineering integration, but under the project’s conservative standard it is not a defensible novel architecture.

## Frozen measured-data status

The original frozen V6 family gate remains failed: 24/24 mapped candidate systems were protected-family tainted, with zero clean components against the preregistered protected-family screen. The minimum was five independent quality-controlled fixed-backbone paired systems, so the gate is not relaxed.

The AB-Bind paired diagnostic remains descriptive only: 51 same-antibody single-mutant measurements across two target contexts, but only three binder systems, no matched measured quality control, and protected-family overlap.

The AbDesign AbDist fallback is now complete under its frozen nested antigen-cluster CV protocol. Its equal-PDB mean Spearman was `-0.0728912083`, with 95% antigen-cluster bootstrap interval `[-0.2370554009, 0.0835279469]`. This does not provide reliable positive rank correlation and is preserved as a negative/diagnostic baseline.

## Additional measured-data audit completed after the V6 freeze

Two public Open AlphaSeq parquet datasets were inspected without changing the frozen V6 decision:

### VHH72 / `YM_0549`

- 299,910 assay rows.
- One 125-aa VHH parent.
- Seven non-null target protein sequences in the current public parquet.
- 1,599 exact single-amino-acid substitutions with finite assay values.
- 1,595 exact singles measured with finite values in at least two target contexts.
- 1,556 exact singles have `sufficient_replicate_observations=true` in at least two target contexts.
- 1,526 exact singles additionally have `above_background=true` in at least two target contexts.

### PP489 / `YM_0693`

- 134,580 assay rows.
- One 247-aa scFv parent.
- Two target protein sequences (human and mouse TIGIT).
- 1,377 exact single-amino-acid substitutions with finite assay values.
- 1,313 exact singles have finite values in both target contexts.
- 1,153 exact singles have sufficient replicate observations in both contexts.
- 1,028 exact singles additionally pass `above_background=true` in both contexts.

These are valuable same-mutation/multi-target mechanistic diagnostics, but **they are only two binder families and both fail the already-frozen protected-family independence screen**. Using the exact V6 BLOSUM62 whole-chain/domain rule against the 3,875 protected anchor sequences, both parent systems are `ANCHOR_TAINTED`. They therefore do not rescue the V6 family-generalization gate.

A-Alpha Bio’s Atlas metadata describes a larger `ab1628` campaign with many VHH parents, local mutations, and many antigens, which would be unusually well matched to the desired supervision regime. The dataset is access-controlled/locked rather than an immediately usable public source, so it is not counted as available evidence.

A separate public bZIP resource now provides a much larger mutation-by-partner matrix and is appropriate for mechanism diagnostics, but it is still one structural family and prior work already models specificity on that landscape. It cannot by itself prove a family-general protein-binder architecture.

## Next narrower mechanism

The next candidate is deliberately narrower and is **not yet a novelty claim**:

> Learn a target-conditioned categorical residual only after projecting the raw target/interface logit field out of explicitly defined generic-quality nuisance directions under the local geometry of the fixed inverse-folding prior, and supervise that residual only with matched interaction contrasts.

One possible mathematical form is:

`z_i(a) = log P0_i(a|B) + q_i(a|B) + u_i(a;T,G)`

with a raw interaction field `g_i(a;T,G)` and a hard projection

`u = Pi_perp_Q^F(g)`

where `Q` spans prespecified generic-quality nuisance directions and the projection uses a metric induced by `P0` (for example a categorical/Fisher metric). A categorical gauge must also be fixed. The final distribution is `softmax(z)`.

The intended distinction is **architectural non-leakage by construction**, not target awareness, quality disentanglement, multistate design, or a zero-sum gauge. The interaction branch would be forbidden from expressing directions already assigned to generic protein-quality effects.

This candidate survives only as a research hypothesis because the exact prior-art audit has not yet found a protein-design paper using this particular hard nuisance-orthogonal target-conditioned logit projection. Adjacent ingredients — gauge fixing, orthogonality, information geometry, quality/interaction decomposition, and target-aware design — are all established. Therefore the burden of proof remains high.

## Required falsification tests before any novelty claim

1. **Nuisance leakage:** the projected interaction residual must have negligible recoverable correlation with measured/predicted quality directions compared with an unconstrained target head.
2. **Target dependence:** target permutation, partner swap, null-target and wrong-target controls must destroy the interaction residual’s predictive value.
3. **Matched-contrast utility:** the interaction residual must improve same-mutation cross-target contrast prediction beyond binder-only ProteinMPNN, complex ProteinMPNN, a generic quality model, a naive target-conditioned model, and an unconstrained additive residual.
4. **Family transfer:** mechanism development may use tainted/single-family data, but any final generalization claim requires genuinely independent binder and target families under a newly frozen screen. The original final holdout remains sealed.
5. **Ablation identifiability:** removing the hard projection while holding capacity/budget fixed must measurably increase quality leakage or reduce matched-contrast generalization; otherwise the proposed mechanism has no empirical identity.

## Current decision state

- Broad target-differential / quality-disentangled 20-AA architecture: **rejected as novelty claim**.
- AbDist fallback: **finished; negative primary rank result preserved**.
- Open AlphaSeq VHH72/PP489 paired-data audit: **finished; useful diagnostic data but protected-family tainted**.
- Hard nuisance-orthogonal residual: **unproven candidate; exact prior-art search and falsification benchmark still required**.
- Original final holdout: **untouched**.
- PR #5 / PR #6 and all negative checkpoints: **preserved**.

**Next highest-value action:** implement a minimal, frozen mechanism benchmark on public multi-phenotype/multi-partner data (JUN/bZIP and/or KRAS ddPCA) that compares an unconstrained target residual against the hard nuisance-orthogonal residual with matched capacity and explicit leakage tests. Only if that mechanism both survives the final exact-prior-art audit and produces a distinct falsifiable benefit should it be frozen as the next architecture experiment.
