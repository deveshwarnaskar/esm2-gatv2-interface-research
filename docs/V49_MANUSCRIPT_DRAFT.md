# RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion

## Abstract

Experimental mutation landscapes are often available for several related interaction contexts while a new context can only be measured sparsely. We study the resulting low-shot landscape-completion problem: complete or matched-complete mutation-response landscapes are available for sibling contexts, a previously unseen target context provides only a small calibration panel, and the remaining target landscape must be ranked without using target evaluation outcomes for model selection. We introduce RA-SACT, a non-parametric regime-adaptive transfer policy. RA-SACT first selects a strong experimental-only calibrated-transfer expert (ACST). A source-only reliability test then asks whether partner-sequence distance tracks source landscape distance closely enough to justify sequence-informed transfer. Sequence-aware transfer is admitted only when this relation is significant and when source-only inner validation prefers the sequence-calibrated expert; otherwise RA-SACT returns ACST exactly. In JUN/bZIP, RA-SACT retains a sequence-aware gain over ACST (macro Spearman `0.6309` versus `0.6153`, paired 95% CI for the difference `[0.0081,0.0240]`, wins `34/52`). In MYO3 SH3, always-on sequence transfer is significantly worse than the experimental-only selector, while RA-SACT rejects the sequence channel in all frozen folds and exactly recovers the stronger baseline (`0.7661`). A prospectively frozen, non-sensitive independent cyclin/SCAPER confirmation again rejects sequence transfer before outer scoring and returns ACST exactly at Spearman `0.8579`, while the rejected sequence-aware SACT expert reaches only `0.7843`. Frozen ablations show that sequence information explains most of the JUN gain but causes negative transfer in SH3. The contribution is therefore not a new attention mechanism or protein language model, but a narrow low-shot sibling-context completion formulation with a source-only reliability safeguard against negative transfer.

## 1. Introduction

Deep mutational scanning and related multiplexed assays can measure mutation-response landscapes at high throughput, but complete measurements are rarely available for every interaction partner or experimental context of interest. A common practical asymmetry is that several related contexts have already been measured extensively while a new target context can only be assayed at a small number of calibration mutations. This motivates a distinct prediction problem: use measured sibling-context landscapes and a tiny target-specific panel to complete the remaining unseen target landscape.

Existing protein-fitness methods already cover several neighboring settings. ProteinNPT addresses label-scarce, multi-task protein property prediction with a non-parametric transformer. METALIC meta-learns across protein-fitness tasks and conditions on small support sets at inference. PRIMO performs few-shot adaptation through in-context learning and test-time training. FSFP adapts protein language models with tens of target labels using meta-transfer learning, ranking losses, and parameter-efficient tuning. Multi-source DMS transfer, collaborative filtering, sequence-similarity priors, target-aware source selection, and mixture-of-experts gating are also established ideas. RA-SACT therefore does not claim novelty for these ingredients individually.

Our focus is narrower: one mutable object is held fixed across sibling interaction contexts; source contexts provide matched mutation landscapes; an unseen target context provides a small calibration panel; and the rest of the target landscape is evaluated under strict outer-score isolation. The central methodological question is not merely whether sequence similarity can help transfer, but whether source data can determine when that auxiliary cue is trustworthy enough to use without causing negative transfer.

RA-SACT addresses this with a conservative two-stage policy. First, it fits/selects an experimental-only calibrated-transfer expert. Second, using source contexts only, it tests whether partner-sequence distance is positively associated with response-landscape distance. If that source-only reliability test fails, RA-SACT returns the experimental-only prediction exactly. If the gate passes, sequence-informed transfer is still used only when source-only inner evaluation strictly outperforms the experimental-only family. This design makes the sequence channel optional rather than mandatory.

The empirical results reveal the intended regime dependence. In JUN/bZIP, sequence-aware transfer is useful and RA-SACT preserves a statistically supported gain. In MYO3 SH3, always-on sequence transfer is harmful and RA-SACT falls back exactly. A preregistered independent human cyclin/SCAPER experiment provides orthogonal confirmation of the fallback branch: the source-only gate rejects sequence transfer before target outer scoring, and the rejected SACT expert performs substantially worse than the selected experimental-only path.

## 2. Related Work and Claim Boundary

### 2.1 Label-scarce protein fitness prediction

ProteinNPT, METALIC, PRIMO, FSFP and related methods establish that protein-fitness prediction can benefit from sparse target labels, in-context conditioning, meta-learning, and learned protein representations. These works invalidate any broad claim that RA-SACT is the first few-shot protein-fitness predictor.

### 2.2 Multi-source and multi-assay transfer

Multi-source DMS methods, multi-task protein models, multi-objective methods such as SynFit, and older collaborative-filtering approaches establish transfer across measured protein properties or assays. RA-SACT therefore does not claim novelty for multi-source transfer, multi-assay learning, or collaborative filtering.

### 2.3 Sequence-aware expert selection

Sequence similarity, target-aware source selection, reliability gating, and mixture-of-experts policies all have substantial prior art. The potentially distinctive element of RA-SACT is the complete access regime plus the exact conservative policy: sibling-context measured landscapes, a wholly unseen context with tiny calibration, a source-only sequence/landscape reliability decision, and exact experimental-only fallback under strict outer-score isolation.

### 2.4 Legacy project components

The research program previously explored ESM-2, GATv2, structural channels, and related neural architectures. These are not components of the validated V49 predictor. GATv2 is an expressive dynamic graph-attention mechanism, and ESM-2 is a large protein language-model family, but the final validated RA-SACT core is deliberately non-parametric and does not require either component.

## 3. Problem Formulation

Let `S` denote source interaction contexts. Each source context `s` provides a matched response vector over mutation features `m_1,...,m_M`:

`y_s = [y_s(m_1),...,y_s(m_M)]`.

For an unseen target context `t`, only a calibration subset `A` is observed. The disjoint remainder `E` is held out for outer evaluation. Partner sequences `q_s` and `q_t` may be available for the sequence-aware expert. Target outcomes on `E` are forbidden from gating, candidate selection, calibration design, hyperparameter selection, and debugging.

The primary metric is Spearman rank correlation because the task is to recover the relative target mutation landscape rather than only calibrated magnitudes.

## 4. Methods

### 4.1 Experimental-only calibrated transfer (ACST)

The frozen ACST matching family uses centered calibration distance. For source `s`,

`d_ACST(t,s) = mean_{m in A} (((y_t(m)-mean(y_t[A])) - (y_s(m)-mean(y_s[A])))^2)`.

The frozen ACST family contains source consensus, nearest calibrated source, KNN averaging with `k in {2,3,5,10}`, softmax calibration weighting with scales `{0.1,1,10,100}`, and ridge combinations with `lambda in {0.01,0.1,1,10,100}`. Candidate selection is performed with leave-one-source-context-out inner evaluation on source contexts only.

### 4.2 Sequence-calibrated transfer (SACT)

Partner-sequence distance is normalized unit-cost Levenshtein distance:

`d_seq(i,j) = Lev(q_i,q_j) / max(|q_i|,|q_j|)`.

The frozen SACT implementation uses raw, uncentered calibration MSE,

`d_SACT(t,s) = mean_{m in A} (y_t(m)-y_s(m))^2`.

For candidate `(tau,beta)`, source weights satisfy

`log w_s = -d_SACT(t,s)/tau - beta*d_seq(t,s)`,

followed by stable softmax normalization and weighted source-landscape averaging. The frozen grid is `tau in {0.1,1,10,100}` and `beta in {0,0.5,1,2,4,8,16}`.

The centered ACST distance and raw SACT distance are intentionally retained because these are the numerical semantics used by the frozen V25/V36/V49 scorers. The standalone reference module `src/v49_ra_sact_reference.py` regression-locks this distinction. Unifying the distances would constitute a new method version rather than documentation cleanup.

### 4.3 Source-only reliability gate

Using source contexts only, RA-SACT constructs pairwise sequence distance `D_seq` and response-landscape distance `D_land = 1 - Spearman(y_i,y_j)`. It correlates their upper triangles with Spearman `rho` and applies a one-sided Mantel permutation test with 5,000 permutations. Sequence transfer is eligible only if `rho > 0` and `p < 0.05`.

### 4.4 Conservative expert policy

If the gate is ineligible, RA-SACT returns ACST exactly. If the gate is eligible, source-only inner evaluation compares the best ACST and SACT candidates. SACT is used only if its inner score is strictly greater; exact ties return ACST.

This creates two independent barriers to sequence use: source-level statistical eligibility and source-only predictive usefulness.

## 5. Experimental Design

### 5.1 JUN/bZIP development regime

JUN/bZIP provides the sequence-helpful development regime. The frozen protocol uses 12 calibration mutations and a disjoint evaluation set. Six frozen folds determine regime-level behavior.

### 5.2 MYO3 SH3 protection regime

MYO3 SH3 provides a sequence-harmful development regime. The sequence channel is evaluated against the matched experimental-only selector under the same frozen outer-fold design.

### 5.3 Independent cyclin/SCAPER confirmation

A non-sensitive human cyclin docking dataset was prospectively frozen before opening the outcome workbook. The mutable background was deterministically fixed to SCAPER and the target to B3. The final all-context intersection contained 245 substitutions. Twelve source-derived calibration variants were selected without B3 evaluation access, leaving 233 disjoint target evaluation variants across 13 residue positions. The independent workflow mechanically verified frozen V49 and preregistration ancestry before scoring.

## 6. Results

### 6.1 RA-SACT preserves the positive JUN sequence-transfer regime

RA-SACT reaches macro Spearman `0.6309003079` versus ACST `0.6152611202`, a gain of `+0.0156391877`. The paired bootstrap 95% CI is `[0.0081278630,0.0239528341]`, and RA-SACT wins on `34/52` held-out partner identities. The gate is eligible in `6/6` folds and the sequence-aware expert is selected in `6/6` folds.

Frozen ablations show that sequence information explains most of this gain: sequence-only transfer reaches `0.6285874740`, while calibration-only transfer reaches `0.6128066686`.

### 6.2 RA-SACT avoids negative transfer in MYO3 SH3

RA-SACT rejects sequence transfer in all four frozen SH3 folds and exactly reproduces SIMPLE_SELECTOR at macro Spearman `0.7661099865`. Historical always-on SACT reaches `0.7587466262`, a difference of `-0.0073633603` relative to the experimental-only fallback, with 95% CI `[-0.0116776316,-0.0031207827]`. Sequence-only transfer is worse still (`0.7562879555`; difference `-0.0098220310`, 95% CI `[-0.0182651189,-0.0011470985]`).

### 6.3 Independent cyclin/SCAPER confirmation exercises the protective branch

The preregistered independent dataset passes qualification with 245 complete substitutions across 11 cyclin contexts. The source-only reliability statistic is `rho=0.0737910139` with one-sided Mantel `p=0.2881423715`; therefore the sequence channel is ineligible before target outer scoring.

RA-SACT returns ACST exactly at target B3 Spearman `0.8579108844`. The conservative residue-position block 95% CI is `[0.7009344892,0.9147948672]`. The rejected sequence-aware SACT expert reaches only `0.7843338153`. Thus the independent experiment directly demonstrates prospective rejection of a harmful auxiliary sequence path.

### 6.4 Integrity and reproducibility

All ten frozen V49 R1 checks pass. Historical V37 reference behavior is reproduced to `1e-12` tolerance after a verification-only bookkeeping correction that did not alter V49 predictions, gates, folds, thresholds, candidate grids, budgets, or metrics. The original protected final holdout remains sealed throughout all development, ablation, and independent-confirmation work.

A standalone reference implementation (`src/v49_ra_sact_reference.py`) exposes the frozen source-only fitting and unseen-target prediction policy without accessing any protected data. Exact-regression tests compare its sequence distances, ACST predictions, SACT predictions, Mantel gate, candidate selection, and final outer prediction against the archived V25/V36/V49 implementation.

## 7. Discussion

The experiments support an asymmetric interpretation. Sequence-aware transfer is useful in at least one regime, but it is not generally reliable. A method that always injects sequence similarity therefore risks negative transfer. RA-SACT converts sequence similarity from a mandatory prior into a conditionally admitted source of information.

The independent cyclin result is important because it was not selected to showcase a positive sequence effect. Instead, it prospectively tests the policy's conservative branch and finds that the rejected sequence-aware expert is materially worse. This strengthens the argument that the gate performs a useful scientific role rather than merely reproducing a development-set artifact.

The method's simplicity is intentional. RA-SACT is not a new neural architecture. Its contribution is a controlled access setting and auditable decision rule. This also sharpens the manuscript claim: the paper should emphasize regime-adaptive reliability and negative-transfer protection, not architectural complexity.

## 8. Limitations

First, the strongest positive sequence-aware evidence remains concentrated in JUN/bZIP. The independent cyclin confirmation validates fallback/protection, not a second positive sequence-aware gain.

Second, the independent mutable object is a 13-residue docking motif rather than a full folded protein. This provides orthogonal policy evidence but is weaker than an independent full-protein replication.

Third, the cyclin partner representation uses canonical full-length reviewed sequences rather than assay-specific truncated constructs. This representation was frozen before outcome access and must be reported rather than repaired post hoc.

Fourth, no literature search can prove worldwide novelty. The surrounding space includes strong few-shot, multi-task, non-parametric, PLM, collaborative-filtering, and source-selection methods. The novelty claim must remain narrow.

Fifth, the final core does not include ESM-2, GATv2, RFdiffusion, or ProteinMPNN despite those components appearing in the broader project history.

Sixth, ACST and SACT retain different historical calibration-distance definitions. This is now explicitly documented and regression-locked, but it is a design inheritance rather than a theoretically derived necessity and is a reasonable target for a future prospectively defined method version—not for retrospective V49 cleanup.

## 9. Conclusion

RA-SACT provides a conservative policy for low-shot partner-specific mutation-landscape completion. It retains sequence-aware gains when source evidence supports sequence transfer, while reverting exactly to a strong experimental-only calibrated-transfer expert when that relationship is unsupported. Development ablations and a prospectively frozen independent human cyclin experiment support the negative-transfer-avoidance interpretation. The method is therefore a publication candidate under a narrow formulation/policy claim, not a claim of a newly invented protein-modeling primitive.

## References to include in manuscript bibliography

- Notin P, Weitzman R, Marks DS, Gal Y. ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers. NeurIPS 2023. DOI: `10.52202/075280-1458`.
- Beck J et al. METALIC: Meta-Learning In-Context with Protein Language Models. ICLR 2025.
- Teufel F et al. Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training (PRIMO). arXiv:2512.02315, 2025.
- Zhou Z et al. Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning. Nature Communications 15, 5566 (2024). DOI: `10.1038/s41467-024-49798-6`.
- Chen et al. Learning protein fitness landscapes with deep mutational scanning data from multiple sources. Cell Systems (2023). DOI: `10.1016/j.cels.2023.07.003`.
- Tu T et al. SynFit: Synergistic Contrastive Learning for Multi-Objective Protein Fitness Prediction and Optimization. bioRxiv (2026). DOI: `10.64898/2026.05.21.726972`.
- Brody S, Alon U, Yahav E. How Attentive are Graph Attention Networks? ICLR 2022.
- Lin Z et al. Evolutionary-scale prediction of atomic level protein structure with a language model. bioRxiv 2022; ESM-2/ESMFold.
- Örd et al. High-throughput investigation of cyclin docking interactions reveals the complexity of motif binding determinants. Nature Communications 16:7622 (2025). DOI: `10.1038/s41467-025-62765-z`.
