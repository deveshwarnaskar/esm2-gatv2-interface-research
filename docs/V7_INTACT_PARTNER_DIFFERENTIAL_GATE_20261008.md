# V7 IntAct partner-differential data and collision gate — 2026-10-08

**Status: PUBLIC MULTI-PARTNER SIGNAL VERIFIED; ARCHITECTURE NOVELTY NOT YET AUTHORIZED. Novelty claim: NONE.**

This checkpoint follows the V6 paired-data NO-GO and the SEPIA open-data access NO-GO. It does not reopen V5/V6 thresholds, PR #5, PR #6, historical validation data, or the original final holdout.

## 1. New public data route: current IntAct mutation release

The current public IntAct mutation flat file was downloaded directly from:

https://ftp.ebi.ac.uk/pub/databases/intact/current/various/mutations.tsv

Frozen local SHA256:

4fb9438fe5686c2099afde0349b4e167c5ff5a6a8c1e861c5b95f4c041b963bd

A new reproducible audit script, scripts/external_data/audit_intact_partner_mutations.py, uses only curated interaction-effect labels and performs no model-based case selection. It keeps canonical one-residue substitutions, requires a clean binary protein interaction, maps the mutated protein to the interaction participants, and treats curated increase versus decrease/disrupt labels as qualitative interaction-direction effects.

Frozen result under esults/v7_intact_partner_mutation_audit_20261008/:

- IntAct rows read: **89,941**
- rows carrying increase/decrease/disrupt interaction-effect annotations: **44,988**
- canonical single-AA effect rows: **39,103**
- clean binary single-AA effect rows: **29,519**
- unique clean binary substitutions: **15,305**
- same exact substitution observed against >=2 partners: **2,643**
- mutated proteins represented in those multi-partner substitutions: **1,017**
- exact substitutions with at least one exclusively increasing partner and one exclusively decreasing partner: **240** across **131** mutated proteins
- stricter same-mutation + same-publication opposite-partner cases: **157 unique substitutions**, across **90 mutated proteins**, **85 publications**, and **770 partner contexts**

The same-publication screen is important because it avoids pretending that absolute assay scales from unrelated papers are comparable. Even here the labels remain heterogeneous qualitative experimental evidence, not uniform Kd or ΔΔG.

## 2. Why the sign-reversal subset is scientifically useful

If the **same amino-acid substitution** increases one interaction but decreases another in the same experimental study, a purely target-independent folding/expression effect cannot by itself explain the sign reversal. This creates a direct interaction-specific supervision signal without requiring us to subtract incomparable numeric assay scales across papers.

A possible estimand for mutation m and partners p+ and p- is only ordinal:

Delta_partner(m; p+, p-) = effect(m,p+) - effect(m,p-)

where p+ and p- are chosen because the curated experiment reports opposite directions. We do **not** assign fake kcal/mol magnitudes to IntAct direction labels.

## 3. Fresh collisions that materially narrow the architecture

### PLM-interact (Nature Communications 2025)

PLM-interact already uses IntAct mutations that increase/decrease interaction strength/rate and fine-tunes a protein-pair model on WT protein, mutant protein and interaction-partner triplets. Its paper reports 6,979 annotated effects in its frozen release and publicly releases the mutation-effect dataset. Therefore generic learn mutation effect conditional on partner from IntAct is prior art.

### eSIG-Net (Nature Methods 2026)

eSIG-Net explicitly predicts interaction-specific perturbations caused by single mutations and is designed to distinguish similar WT/mutant sequence triplets. Generic partner-specific mutation-effect prediction is occupied.

### SynFit (2026)

SynFit jointly trains across six KRAS binding DMS assays (RAF1, PIK3CG, RALGDS, SOS1, DARPin K27, DARPin K55), with **2,418 variants per partner** in its released KRAS table. It learns shared and property/assay-specific representations and reports disentangling stability-mediated effects from functional disruptions. Multi-partner DMS learning and stability/function separation are therefore not novel by themselves.

### JUN/bZIP genetic architecture study (Nature Communications 2024)

This work explicitly compares the **same JUN mutation across many binding partners** and fits a thermodynamic model separating general mutation effects from partner effects, then analyzes specificity-changing residuals. Therefore the conceptual decomposition into target-independent mutation quality plus partner-specific interaction effect is established prior art.

### DSSA-PPI / PPIFormer (Chemical Science 2026)

DSSA-PPI combines an equivariant complex-structure encoder with ESM-2 sequence features. Its interface model emits a **20-amino-acid probability distribution for each residue**, and during fine-tuning uses WT-versus-mutant log-odds from those logits to predict experimental PPI DeltaDeltaG. It performs saturation mutation scans and experimentally guided peptide optimization. This is a strong collision with claims based on structure + ESM-2 + partner context -> 20-AA logits -> mutation utility.

### ProteinGuide / ADFLIP and related guidance methods

Generic external property predictors can already guide pretrained inverse-folding/generative models. Therefore turning a partner-specific mutation predictor into a sequence generator through post-hoc guidance is not, by itself, a new architecture.

## 4. Consequence for the prior V6 candidate

The previous broad target-differential/quality-disentangled 20-AA candidate is now **even less defensible as a novelty claim**. Its ingredients are jointly covered much more closely than the earlier audit recognized:

- multi-partner mutation effects: PLM-interact, eSIG-Net, SynFit, JUN/bZIP;
- general-versus-specific effect decomposition: JUN/bZIP, SynFit, DETANGO/de Kanter-type work;
- structure + ESM/PLM + 20-AA residue logits + experimental mutation affinity: DSSA-PPI/PPIFormer;
- converting predictors into generative guidance: ProteinGuide/ADFLIP;
- multistate sequence preferences: ProteinMPNN/Odin-Multi and related work.

**Verdict: reject the old V6 IQDI-style mechanism as the project's final novel architecture.** Do not rescue it by renaming the residual or by claiming novelty from its 20-AA output.

## 5. Narrower conditional candidate produced by this checkpoint

A more defensible next question is not generic partner-aware mutation prediction. It is whether a fixed-backbone inverse-folding distribution can be trained **directly from same-study cross-partner sign reversals** such that its partner-specific amino-acid residual is identifiable without fitting raw assay magnitude.

Conceptually:

P(a_i | B,p,G) = softmax(log P0_i(a|B) + q_i(a|B) + r_i(a|p,G))

where:

- P0 is frozen binder/protein structural prior;
- q is target-independent sequence/fold/quality preference;
-  is partner-specific interaction residual;
-  is centered across the observed partner panel for identifiability;
- sign-reversal supervision compares the **same mutation** across partners within the same publication, so the target-independent q cancels from the primary contrast.

A primary pairwise loss would use only ordering/sign information, for example requiring the predicted residual mutation effect for an experimentally increasing partner to exceed the same mutation's predicted residual effect for an experimentally decreasing partner. Absolute IntAct label magnitudes are never invented.

### Current status of this narrower candidate

**CONDITIONAL / NOVELTY UNPROVEN.** The present search has not verified an exact paper that trains a normalized inverse-folding 20-AA distribution specifically from same-study same-mutation cross-partner sign reversals with a centered target-specific residual and tests it on both mutated-protein and partner-family holdouts. But absence is not established, and several methods above are close enough that a fresh exact full-text/code audit remains mandatory.

## 6. Data/identifiability caveats before training

The IntAct signal is promising but not yet a training authorization:

1. IntAct effect types are heterogeneous experimental annotations, not a uniform quantitative affinity scale.
2. The mutation TSV does not itself provide a fixed complex backbone or standardized structure provenance.
3. Some large multi-partner studies may contain systematic assay biases or indirect/contextual interaction effects.
4. Same-publication sign reversal reduces assay-scale confounding but does not automatically prove direct thermodynamic binding specificity.
5. The 90 mutated proteins and their partners still require sequence retrieval, structural mapping and protected-history family screening.
6. A family split must separate both the mutated protein and partner families; random mutation-row splitting is unacceptable.

## 7. Immediate next gate

Before any successor training:

1. resolve sequences for the 157 same-publication sign-reversal mutations and their 770 partner contexts;
2. remove noncanonical/unresolvable identifiers;
3. screen both mutated-protein and partner sequences against all historical protected anchors using the frozen whole-chain/domain rule;
4. build transitive family components across both sides;
5. audit whether experimental or high-confidence predicted complex structures can be assigned without target leakage;
6. predeclare train/development/confirmation family splits;
7. finish the exact collision audit specifically for **sign-reversal-supervised normalized 20-AA inverse folding**, not for generic partner-aware mutation prediction.

Only if enough independent components survive should the architecture be frozen and trained.

## Decision log

**FACTS:** a public multi-partner mutation-effect signal now exists at much larger family breadth than the failed antibody-only V6 route; 157 same-study sign-reversal substitutions span 90 mutated proteins and 85 publications under the current conservative parser.

**FAILURES:** the former IQDI-style novelty claim collides with substantially closer 2024–2026 work; SEPIA is not openly reproducible in the current workflow; no structure/family certification has yet been completed for the IntAct sign-reversal subset.

**HYPOTHESIS:** same-study same-mutation cross-partner sign reversal may provide a scale-robust interaction-specific supervision signal for an amortized 20-AA design residual.

**NOVELTY:** unproven. No final architecture claim yet.
