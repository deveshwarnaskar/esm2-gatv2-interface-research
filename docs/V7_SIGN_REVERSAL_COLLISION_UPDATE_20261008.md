# V7 exact collision update after public sign-reversal discovery — 2026-10-08

**Status: prior sign-reversal residual architecture is NOT frozen as novel. Novelty claim: NONE.**

This update is literature/capability evidence only. It does not alter the already frozen V7 IntAct family thresholds and does not inspect V7 family-screen outcomes.

## New collisions that close more of the previous gap

### MIPPI — Research 2023

Liu et al., *Inferring the Effects of Protein Variants on Protein–Protein Interactions with Interpretable Transformer Representations*, DOI `10.34133/research.0219`.

MIPPI is trained on IMEx experimental mutation-effect annotations and takes mutation-bearing protein sequence plus interaction-partner sequence to classify mutation effects on that particular PPI. The paper explicitly motivates partner conditioning because the same missense mutation can have different effects with different partners, and analyzes same-mutant/different-partner predictions.

**Collision:** partner-specific mutation-effect learning from IMEx/IntAct-like categorical labels is already prior art. The project cannot claim novelty from the IntAct sign-reversal dataset geometry itself or from a sequence model that predicts which partner a mutation helps/hurts.

### PLM-interact — Nature Communications 2025

Liu et al., DOI `10.1038/s41467-025-64512-w`.

PLM-interact uses IntAct mutations that increase/decrease interaction rate or strength. Its frozen paper cohort contains 6,979 annotated mutation effects, each represented by WT sequence, mutant sequence and WT interaction-partner sequence; it predicts mutation effect from the change in modeled PPI probability.

**Collision:** PLM fine-tuning on experimentally annotated partner-conditioned mutation direction is occupied.

### JUN/bZIP specificity landscapes — Nature Communications 2024

Bendel et al., DOI `10.1038/s41467-024-53195-4`.

The study measures hundreds of JUN mutations across approximately the full human bZIP partner family and explicitly decomposes mutation effects into a general binding-energy component shared across partners and partner-specific residuals. Some individual mutations increase interaction with some partners and decrease it with others.

**Collision:** the conceptual separation `general mutation effect + partner-specific interaction residual`, including same-mutation cross-partner sign changes, is established experimental/modeling prior art.

### PPIFormer — ICLR 2024

Bushuiev et al., *Learning to design protein-protein interactions with enhanced generalization*.

PPIFormer is pretrained by structural masked residue modeling on protein–protein interfaces. It infers probabilities of possible amino-acid substitutions and uses WT-vs-mutant log odds from those probabilities for experimental PPI mutation `ddG` prediction; it reports generalization to unseen PPIs and mutation prioritization.

**Collision:** `complex structure -> per-residue amino-acid probabilities -> mutation utility by log odds` is already prior art.

### DSSA-PPI — Chemical Science 2026

Wu et al., DOI `10.1039/D5SC08898D`.

DSSA-PPI combines PPIFormer-style equivariant complex structure modeling with ESM-2 sequence representations. It uses residue-type logits/probabilities and WT-mutant log odds to predict experimental PPI `DeltaDeltaG`, performs saturation mutation ranking and reports experimentally validated peptide optimization.

**Collision:** structure + ESM-2 + 20-AA residue preference/logits + experimental PPI mutation utility is directly occupied. This is particularly damaging to any claim that the former CIGAT/ESM2/GAT-style target-aware 20-AA output becomes novel simply by changing the loss to mutation measurements.

### SynFit — bioRxiv 2026

Tu et al., DOI `10.64898/2026.05.21.726972`.

SynFit learns shared and objective-specific PLM representations from multi-fitness measurements. Its public repository includes six KRAS partner-binding DMS objectives (RAF1, PIK3CG, RALGDS, SOS1, DARPin K27 and K55) on matched variants.

**Collision:** learning shared/general versus assay/partner-specific mutation effects from a multi-partner DMS panel is not by itself new.

### Odin-Multi — bioRxiv 2026

Brasas et al., DOI `10.64898/2026.09.08.749745`.

Odin-Multi explicitly optimizes one shared binder sequence across several on-target and off-target complex contexts, with attractive and repulsive objectives and a shared 20-AA sequence tensor.

**Collision:** simultaneous on/off-target 20-AA sequence optimization and residue-level specificity objectives are occupied.

### Property-guided generation

ProteinGuide and related guidance methods already show that experimentally trained property predictors can steer ProteinMPNN and other sequence generators. Therefore `train a partner-specific mutation predictor, then use it to guide ProteinMPNN` is a composition of established capabilities, not a defensible architecture novelty claim by itself.

## Consequence

The previous narrow idea

`P(a_i|B,T) = softmax(log P0_i(a|B) + q_i(a|B) + r_i(a|T,G))`

with `q` interpreted as general quality and `r` as partner-specific interaction is **not enough to freeze as the project's novel architecture**, even if `r` is trained from same-study sign reversals. The sign-reversal loss is useful for identifiability, but current evidence supports treating it as a supervision/benchmark innovation rather than a clearly novel architecture.

**Architecture verdict for this form: REJECT AS FINAL NOVEL ARCHITECTURE.** It may remain a baseline/control.

## Next narrower conditional architecture question

The next architecture audit should focus on a genuinely relational object rather than another absolute target-conditioned logit head:

**learn the change in amino-acid preference caused by switching from one partner context to another, directly from a paired target-context representation.**

Conceptually, for the same fixed protein/binder backbone and design site:

`Delta u_i(a; T1 <- T0) = TargetSwitchNet(B, G1, G0, T1, T0)`

and

`P_specific(a_i | B, T1 vs T0) = softmax(log P0_i(a|B) + Delta u_i(a; T1 <- T0))`.

The key architectural requirement is that `TargetSwitchNet` sees the **pair of partner/interface contexts jointly** and predicts a *preference shift*, not two independently computed absolute target scores subtracted after the fact. Candidate structural constraints are:

1. identity: `Delta u(T <- T) = 0`;
2. partner-swap antisymmetry: `Delta u(T1 <- T0) = -Delta u(T0 <- T1)` up to the softmax gauge;
3. target-independent mutation quality cannot enter the primary contrast because the same mutation/backbone appears on both sides;
4. optional path-consistency across three partner contexts is a diagnostic, not a novelty claim by itself.

This is **only a conditional candidate**. Antisymmetry, gauge fixing and multistate design all have broad prior art. The unresolved question is narrower: whether an experimentally supervised, paired-structure **target-switch operator on the 20-AA design distribution** has already been implemented and validated on held-out protein and partner families.

A focused search in this audit found close methods for partner-conditioned mutation prediction, single-complex 20-AA mutation logits, multistate specificity optimization and property-guided generation, but has not yet verified an exact implementation of this paired target-switch operator. That absence is not established globally and is not a novelty claim.

## Experimental prerequisite

Do not implement/train the target-switch candidate yet. It requires BOTH:

- the frozen V7 family gate to pass on public same-study cross-partner mutation evidence; and
- a separately frozen structure-provenance gate showing enough paired partner contexts can be represented without leaking family identity or inventing experimental coordinates.

If either fails, preserve the failure and continue to the next mechanism rather than relaxing thresholds.
