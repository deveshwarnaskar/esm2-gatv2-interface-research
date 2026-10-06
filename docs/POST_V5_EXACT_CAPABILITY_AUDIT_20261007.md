# Post-V5 exact capability audit — 2026-10-07

**Status: active architecture narrowing. Novelty claim: NONE.** The V5 physical pose gate failed 0/270, so wrong-pose contrast is retired as a required training signal. This note updates the 2026-10-07 IQDI candidate with fresh exact-collision evidence and a better identifiable data route.

## Fresh collisions found after the V5 stop

1. **Target-conditioned inverse folding is already crowded.** Layne et al. (2025) explicitly report target-conditioned inverse folding for de novo peptide binder design with in-vitro validation. AgForce (2026) targets antigen blindness in antibody sequence/structure design with gated antigen conditioning, multiple-choice sequence heads and antigen cycle consistency. AAMFM (2026) adds antigen-specific multimodal conditioning and preference optimization. Therefore target conditioning, cross-attention, antigen-sensitive logits, target-cycle losses and target-aware generation are not sufficient novelty.

2. **Assay-guided generation is already generic prior art.** ProteinGuide (Nature Biotechnology 2026) provides on-the-fly conditioning of pretrained sequence generators including ProteinMPNN using experimental property predictors, including multi-property objectives. AuraBind (2026 prospective antibody benchmark) uses a structure-aware pairformer plus binding-fitness adapter and DPO to propose high-affinity antibody variants. AffinityFlow and related antibody maturation methods also optimize sequence with affinity predictors. Therefore merely attaching an affinity head or preference/DPO objective to an inverse folder is not distinctive.

3. **Specificity/multistate sequence design is already explicit.** Odin-Multi (2026) optimizes shared binder sequences with attractive on-target and repulsive off-target objectives and reports experimental specificity/cross-reactivity results. Multistate ProteinMPNN and BAGEL already support multi-target objectives. A target-vs-off-target logit contrast by itself is not novel.

4. **Mutation-effect prediction is also occupied.** AbAgMut-GNN (2026) explicitly compares WT and mutant antibody–antigen complexes for mutation-induced binding free-energy change. De Kanter et al. (2026) experimentally separate protein-quality from interaction effects using control VHHs. The latter is especially important because it demonstrates that many apparent affinity models mostly capture protein quality.

## Important correction to the de Kanter interpretation

The de Kanter study mutates both partners, but the available full text states that the measured comparisons are (a) WT VHH against antigen variants and (b) WT antigen against VHH variants, **not the full cross of VHH variants against antigen variants**. Thus it directly establishes quality-vs-interaction confounding and provides single-side mutation effects, but it does not itself provide the complete binder-variant × target-variant matrix required by the current IQDI double-difference estimand.

That correction matters: we should not cite de Kanter as if it already solved the paired cross-target sequence-design problem.

## New high-value source: SEPIA

The Synthetic Epitope Atlas (Altieri et al., 2026) is much closer to the needed data geometry than the failed pose route.

- 45,430 synthetic epitope proteins (SEPs) were designed against 190 VHHs.
- The paper reports >26 million on/off-target pairwise binding measurements.
- Round 2 includes 11,425 single-point mutant VHHs screened against 19,982 SEPs, yielding a large repeated binder-variant × target panel rather than only one target per variant.
- More than 75,000 mutant VHH/SEP interactions are experimentally positive; the paper states that affinity-sensitive VHH residues differ between different SEPs engaging the same VHH.
- SEPIA currently trains ABACUS, a structure-based **binding classifier/ranker**, not a 20-AA target-conditioned inverse-folding generator.
- The paper explicitly says these local affinity landscapes can support future quantitative variant ranking/zero-shot affinity optimization.

This is the first source inspected in this project that appears capable of making the target-specific sequence effect identifiable without invented wrong-pose labels.

## Strongest surviving capability hypothesis

Replace the pose-centered APUIF question with a panel-factorized interaction-specific sequence-design question.

For binder variant v and target t, model the measured assay signal as

y(v,t) = mu + Q(v) + C(t) + I(v,t) + epsilon

where:
- Q(v) is target-independent binder quality / expression / fold compatibility,
- C(t) is target-specific assay/main effect,
- I(v,t) is the interaction-specific term we actually want to design for.

The decomposition itself is standard two-way fixed-effect/interaction reasoning and is **not** the novelty claim.

The conditional architecture would use frozen binder-only ProteinMPNN P0 for fold-compatible sequence prior and a target-geometry residual u_i(a;t,G) whose supervision is restricted to the interaction residual rather than raw affinity. Output remains a normalized 20-AA distribution:

P(a_i | B,t,G) = softmax(log P0_i(a) + u_i(a;t,G)).

To prevent the target branch from relearning global mutation quality, impose panel centering / orthogonality of the target-dependent residual across assayed targets for the same parent binder and compare against a learned target-independent quality branch. For single substitutions, the model prediction tested is the target-dependent change in amino-acid preference, not raw native-sequence likelihood.

A stronger paired endpoint is

D_i(a; t1,t0) = [u_i(a;t1)-u_i(wt;t1)] - [u_i(a;t0)-u_i(wt;t0)],

compared with the same within-assay difference computed from measured binding. This asks whether the model knows **which amino acid becomes better or worse because the target changed**, after removing a target-independent mutation effect.

## Why this is narrower than existing work

The current audit found many systems that can do one or more of: target-conditioned generation, affinity prediction, DPO/property guidance, multistate specificity, mutation ΔΔG prediction, or quality correction. It has **not yet verified an exact prior implementation that jointly**:

1. learns a fixed-backbone 20-AA binder distribution;
2. conditions that distribution on target structure/identity;
3. uses repeated experimental binder-variant × target-panel measurements to remove target-independent quality effects;
4. trains/evaluates the target-dependent residue preference itself, not just a scalar binder classifier or post-hoc candidate ranker;
5. generalizes the interaction residual to prospectively unseen binder/target families.

This is an unresolved capability gap, not established novelty.

## Mandatory collision baselines before any new training

The exact experiment must include official binder-only and full-complex ProteinMPNN, LigandMPNN where compatible, AntiFold/ESM-IF/AbMPNN for antibody subsets, AgForce/AAMFM where runnable, ProteinGuide using a matched target-conditioned property predictor, Odin-Multi/multistate scoring, a scalar ABACUS-like affinity classifier used for post-hoc mutation ranking, and an AbAgMut-GNN-style mutation-effect predictor. If a generic predictor + ProteinGuide already matches the proposed generator on the same family-disjoint assay, there is no architectural novelty to claim.

## Immediate source gate

Before seeing model performance, determine whether SEPIA raw pairwise measurements, mutant identities, pseudo-structures and parent-family mappings are actually downloadable under usable terms. Freeze source version, hashes, assay censoring, expression/QC fields, parent VHH groups, SEP structural clusters, protected historical anchors and a family-disjoint split. Count independent parent VHH/SEP families and complete mutant×target panels; do not count 26 million rows as 26 million independent examples.

If the raw cross-matrix is not public, do not fabricate it from figures. Fall back to accessible de Kanter/AbDesign/AbAgym data and report the identifiability limitation.

## Current decision

The project has **not** found a proven unique architecture yet. But the surviving path is now substantially sharper: interaction-specific, target-dependent amino-acid design learned from repeated experimental cross-target measurements, with protein-quality explicitly factored out. The failed V5 pose gate removed a weak surrogate and pointed us toward a directly measured sequence-utility problem.

**Novelty claim: NONE pending full-text/code collision audit and source eligibility.**
