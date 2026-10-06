# Candidate architecture specification and identifiability gate — 2026-10-06

**Status: formally specified research candidate, NOT a novel or experimentally supported architecture. Do not train or announce until source and exact-collision gates pass.** This document follows the failed V0 and CAPRI T050 pose gates; neither is reinterpreted.

## 1. What the data can and cannot identify

Suppose a native binder sequence `s*` and a near-native structure `G+` are paired with a physically plausible incorrect pose `G-`, with identical target sequence, target structure, binder sequence/backbone, and design positions. Cross-entropy on `s*` at `G+` and a ranking objective `log P(s*|G+) > log P(s*|G-)` can establish a geometry-sensitive *native-sequence score*. It does **not** determine which of the other 19 amino acids at a design position should improve binding. For a fixed lower value of `P(s*_i|G-)`, the remaining mass may be assigned arbitrarily among 19 alternatives with the same training loss. This is a simple non-identifiability result, not a small-sample problem.

A wrong docking pose may also be an unobserved viable binding mode. Its native-pose label is not a measured nonbinder label. Hence we must not train `G-` with a blanket residue-wise `not s*` target or call native-pose ranking a sequence-design result. Assayed mutant binders/nonbinders or quantitative affinities are the appropriate direct evidence for the sequence-utility claim. DockQ, AF confidence, NLL and self-consistency remain separate proxy axes.

This matters because [Hsu et al., inverse folding of antibody–antigen complexes](https://pmc.ncbi.nlm.nih.gov/articles/PMC10769282/) already compared antibody-only and full-complex ESM-IF against *experimental* mutation binding across CR9114, CR6261 and G6.31, reporting a large antigen-context effect for one H1 screen. [AbBiBench](https://github.com/MSBMI-SAFE/AbBiBench) supplies experimental mutant affinities/structures and official ProteinMPNN, ESM-IF and AntiFold benchmarks. These are mandatory capability and assay baselines, subject to independent-family exclusion and version/mask checks. Broader assay data availability does not automatically grant a family-clean new model-training split.

## 2. Specific capability question

On prospectively separated target and binder families, can a model given an intended target–binder complex and a fixed binder backbone produce **amino-acid probability changes that predict measured effects of substituting designable interface residues**, beyond binder-only ProteinMPNN, full-complex ProteinMPNN/LigandMPNN, antibody-specific inverse folders, and simple fusion? When physically plausible contact-retaining alternative poses are available for the *same* target/binder geometry, do the predictions change in a way that improves mutation/design decisions after controlling interface contact burden, clashes and pose scoring? This is a hypothesis. A negative answer or baseline tie is a valid finding.

## 3. Candidate model APUIF (assay-anchored pose-uncertainty inverse folder)

### Exact interface

- Input: target AA sequence and all-atom or at least N/CA/C/O+side-chain structure; a fixed-position candidate binder N/CA/C/O backbone placed relative to target; optional binder context sequence and fixed/designable mask; optional bounded set of alternative rigid-body poses generated independently of sequence-model scores. Absence of pose ensemble means one intended pose, with uncertainty reported separately.
- Output: normalized 20-AA probabilities per designable binder residue and sampled candidate binder sequences, with the fixed residue identities copied exactly; also uncalibrated per-residue target contribution and uncertainty diagnostics. No scalar docking rank is treated as the primary output.

### Foundation and geometry

- Start with a **frozen, official binder-only ProteinMPNN** probability distribution `P0_i(a|B, context)` on the same design mask. An official full-complex ProteinMPNN and LigandMPNN remain strong baselines, not parts whose performance is assumed inferior. Frozen ESM-2 8M may supply target/binder sequence embeddings only if a preregistered ablation shows incremental value; do not use CIGAT layer 3, 8 Å CA graphs or GATv2 by default.
- Encode target chemical identity and backbone/side-chain heavy atoms, binder backbone local frames and available fixed side chains. Use SE(3)-invariant interchain distances, local-frame orientation and element/charge/hydrogen-bond descriptors, with chain-aware residue IDs and atom-missing masks. No interface feature may contain the held-out designable amino-acid identity.
- A local cross-interface interaction block produces a 20-AA *residual energy vector* `u_i(a;T,G)` at each design position. Existing cross-attention/contact-gate mechanisms are allowed implementation components, not novelty. Constrain each vector to zero mean over `P0_i` so an additive scalar pose classifier cannot masquerade as an amino-acid effect. Produce `P1_i(a|G)=softmax(log P0_i(a)+u_i(a;T,G))`.
- If an independently provided pose ensemble exists, estimate quality/reliability from established docking controls or a separately calibrated module; compute an ensemble distribution via a preregistered probability mixture over pose-conditional `P1`. Report both intended-pose `P1` and ensemble result. A learned gate, mixture or reliability head is established prior art and not claimed novel. A geometry quality model cannot silently see affinity/mutation labels for its held-out family.

### Objectives

1. Native complex inverse-folding NLL on training families only, matched to every baseline. Preserve fold plausibility using a frozen `P0` reference/KL budget and a preregistered non-interface calibration constraint; no native-residue NLL result is interpreted as affinity.
2. **Assay anchor:** where measured single-mutant or combinatorial binding values exist, train a within-target pairwise or censored-likelihood mutant ranking head derived from changes in binder sequence log probabilities or energy `u_i(a)-u_i(wt)`, with assay-direction, replicate and censoring metadata explicit. Use only training families for fitting; do not combine arbitrary incomparable assay units across studies without within-assay normalization. Run binder-only, full-complex and post hoc P1−P0 baselines with the identical assay objective and parameter budget.
3. Pose counterfactual training is at most a separately ablated *regularizer/diagnostic*: use physical negative poses only after prospective eligibility and prohibit a false per-AA nonbinder label. Near-native controls and a contact-matched wrong pose must be reported separately. If their geometry labels support only pose accuracy, do not claim sequence utility from the contrast.
4. Calibrate uncertainty and amino-acid distribution quality (proper scoring/log loss, ECE where justified) on held-out development families, and assess affinity ranking/enrichment with family-cluster bootstrap intervals. No selection on original exposed validation/final holdout.

### Inference and controls

- For each fixed candidate backbone/pose, run the exact same design mask through P0, full-complex ProteinMPNN, LigandMPNN if compatible, AntiFold/ESM-IF for antibody cases, naive difference/fusion and APUIF. Sample equal numbers of sequences with equal decoding budget. Keep target residues fixed.
- Controls: binder-only structure; target sequence without geometry; original target + intended pose; target removed; rigid global transform; near-native pose; physically eligible contact-retaining wrong pose; assay-matched target family swap when experimentally meaningful. Record per-residue probability shifts and mutation enrichment, not merely native sequence recovery.
- Ablations isolate the assay head, atom chemistry, pose ensemble, KL/reference, side-chain features, and any ESM-2 8M sequence embedding. If the strongest matched baseline reaches the same performance, stop the architecture claim.

## 4. Exact-mechanism collision audit, round two

| Proposed ingredient | Closest prior capability | Verdict |
| --- | --- | --- |
| Frozen binder-only P0 + learned per-residue target correction | ProteinMPNN binder-only/full-complex reruns; Refold structural correction and learned residue gate; LOGICA cancellation | **Collision** as a general architecture. |
| Predicted contact and residue gate/cross-attention | ConTact and AgForce | **Collision**. |
| On/off-target or positive/negative context sequence logits | ProteinMPNN multistate, RedNet, Odin-Multi, AlphaDesign | **Collision**. |
| Mutant binding optimization and base inverse-folder adaptation | Hsu et al. assay contrast, SimBinder-IF, AbBiBench and experimental antibody design studies | **Collision** for generic affinity supervision. |
| Structural ensembles and probability/energy design | Caliby, multistate ProteinMPNN and other ensemble design | **Collision** for generic ensemble conditioning. |
| Same-sequence alternative pose scores / residue interface locality | Docking rankers and ESpma (2026) compare same-chain-sequence decoys, with residue-localized PLM features | **Collision** for scoring or pose discrimination, even with per-residue scores. |
| **Intersection:** assayed amino-acid substitution effects explicitly compared under physically controlled, fixed-backbone alternative poses with fold-preserving 20-AA output | No exact implementation verified in the inspected sources; present V0/T050 failed the required pose gate, and assay/pose joint coverage remains unknown | **Unresolved, not established novelty.** A search result without this wording is not proof of absence. |

**Decision:** APUIF is a *conditional experimental specification*, not an authorized new-model training run or a novelty claim. A distinctive architecture is not identifiable from native-sequence/pose pairs alone. Before training, obtain at least five family-clean binder-specific components under V2 and an assay-relevant development/confirmation protocol; determine whether joint measured mutation and eligible pose coverage exists. If absent, report a new benchmark or a negative baseline finding instead of asserting a novel sequence designer. Preserve every failed gate.

## 5. Decision log

- **Facts:** T050 0/357 eligible, V0 393/447 positions lose wrong-pose contacts; Hsu et al. already tested antibody-only/full-complex inverse folding against measured affinity; ConTact/AgForce already have residue-level antigen gates/sequence distributions.
- **Failures:** independent contact-retaining multi-family pose cohort not yet cleared; measured mutation × eligible pose joint coverage unknown.
- **Hypothesis:** controlled pose dependence may improve the *measured mutation effect* decisions beyond established inverse folding in unseen families.
- **Novelty claim:** **NONE**. Neither an acronym nor a new combination of established modules establishes originality.

## 6. Assay source crosswalk and opposed prior evidence

[AbBiBench's public dataset](https://huggingface.co/datasets/AbBibench/Antibody_Binding_Benchmark_Dataset) currently reports 215,699 rows and 63 MB, with a CC-BY-4.0 license; this is a source-size and accessibility fact, **not** a clean split, independent family count, or a computed result. Its official [leaderboard](https://github.com/MSBMI-SAFE/AbBiBench) lists multiple assays rather than one homogeneous outcome. Comparing the displayed assay PDB prefixes to the 67 rows of the [Pierce case manifest](https://github.com/piercelab/antibody_benchmark/blob/master/antibody_antigen_cases.txt) gives direct PDB-ID intersections **1MLC, 2FJG, 4FQI**. Other prefixes still require sequence/domain family screening; a nonmatching ID is not independence. The same study's variant measurements for a target share the same complex template, so variants are not independent families.

[AntiFold's published study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11961221/) reports affinity correlations using experimental variants and notes that, in its anti-lysozyme mutational screen, including the antigen as context did **not** yield a statistically significant affinity-prediction improvement. [Hsu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10769282/) report a strong antigen-context gain for one influenza screen. These are different models, data and assays. Together they make target-interface benefit an empirical question, not an assumption. There is no claim of a family-clean assay × eligible pose intersection yet.
