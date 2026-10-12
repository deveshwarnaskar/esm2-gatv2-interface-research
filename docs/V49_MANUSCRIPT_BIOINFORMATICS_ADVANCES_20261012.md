# RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion

**Target venue:** Bioinformatics Advances  
**Article type:** Original Article  
**Primary category:** Sequence Analysis  
**Status:** submission-ready scientific draft; author metadata and final typesetting fields remain to be filled by the submitting author.

**Authors:** [Author name(s)]  
**Affiliations:** [Affiliation(s)]  
**Corresponding author:** [Name and email]

## Abstract

Complete mutation-response landscapes may exist for several related interaction contexts while a new context can be measured only sparsely. We study this low-shot landscape-completion problem and introduce RA-SACT, a non-parametric transfer policy that uses source data to decide whether partner-sequence information is reliable enough to use. RA-SACT first selects an experimental-only calibrated-transfer expert (ACST). A source-only test then assesses whether partner-sequence distance tracks source landscape distance; sequence-aware transfer is admitted only when this relation is significant and source-only inner validation prefers the sequence-calibrated expert. Otherwise RA-SACT returns ACST exactly. In JUN/bZIP, RA-SACT improves macro Spearman correlation from 0.6153 to 0.6309 (paired 95% CI 0.0081–0.0240; 34/52 wins). In MYO3 SH3, always-on sequence transfer is harmful, whereas RA-SACT rejects it and exactly recovers the stronger experimental-only predictor (0.7661). A prospectively frozen cyclin/SCAPER confirmation again rejects sequence transfer before outer scoring and returns ACST at 0.8579 versus 0.7843 for the rejected sequence-aware expert. RA-SACT therefore provides an auditable safeguard against negative transfer in a narrowly defined low-shot sibling-context setting.

**Keywords:** deep mutational scanning; protein fitness; transfer learning; protein–protein interactions; few-shot learning

## 1 Introduction

Deep mutational scanning (DMS) and related multiplexed assays can measure large mutation-response landscapes, but complete measurements are rarely available for every interaction partner or experimental context. A practically important asymmetry arises when several related contexts have already been measured extensively while a newly encountered context can only be assayed at a small number of calibration mutations. This creates a distinct prediction problem: use measured sibling-context landscapes and a tiny target-specific calibration panel to rank the remainder of the unseen target landscape without using target evaluation outcomes for model selection.

Few-shot protein-fitness prediction is already a well-developed area. ProteinNPT targets label-scarce and multi-task protein property prediction using a non-parametric transformer (Notin et al., 2023). FSFP adapts protein language models with tens of experimentally labelled mutants (Zhou et al., 2024). METALIC meta-learns across protein-fitness tasks and adapts to new tasks with sparse labels (Beck et al., 2025), while PRIMO combines in-context learning and test-time training for unseen assays (Teufel et al., 2025). Multi-source DMS transfer has also been shown to improve fitness-landscape learning across proteins (Chen et al., 2023). These works establish that sparse-label adaptation, multi-task transfer, learned sequence representations and non-parametric prediction are not novel ingredients by themselves.

RA-SACT addresses a narrower access regime. One mutable object is held fixed across sibling interaction contexts; source contexts provide matched mutation landscapes; an unseen target context provides only a small calibration panel; and the target remainder is evaluated under strict outer-score isolation. The central question is not whether sequence similarity can ever help transfer, but whether source data can determine when sequence similarity is reliable enough to admit without inducing negative transfer.

We therefore introduce Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT). The method combines an experimental-only calibrated-transfer family with a sequence-calibrated family and a source-only reliability decision. If the sequence cue is unsupported, RA-SACT returns the matched experimental-only prediction exactly. If the cue is supported, the sequence-aware expert is still used only when source-only inner validation prefers it. The method is deliberately simple and non-parametric; the contribution is the access regime, conservative decision policy, and leakage-controlled evidence rather than a new neural-model primitive.

## 2 Methods

### 2.1 Problem formulation

Let `S` denote source interaction contexts. Each source context `s` provides a response vector over a matched mutation feature set `m_1,...,m_M`,

`y_s = [y_s(m_1),...,y_s(m_M)]`.

For an unseen target context `t`, only a calibration subset `A` is observed. The disjoint remainder `E` is reserved for outer evaluation. Partner sequences `q_s` and `q_t` may be used by the sequence-aware expert. Target outcomes on `E` are forbidden from reliability testing, candidate selection, calibration design, hyperparameter selection and debugging.

The primary outcome is Spearman rank correlation because the task is to recover the relative mutation-response landscape rather than only calibrated magnitudes.

### 2.2 Experimental-only calibrated transfer (ACST)

The frozen ACST family uses centered calibration distance. For source `s`,

`d_ACST(t,s) = mean_{m in A} (((y_t(m)-mean(y_t[A])) - (y_s(m)-mean(y_s[A])))^2)`.

The candidate family includes source consensus, nearest calibrated source, K-nearest-source averaging with `k in {2,3,5,10}`, softmax calibration weighting with scales `{0.1,1,10,100}`, and ridge combinations with `lambda in {0.01,0.1,1,10,100}`. Candidate selection is performed by leave-one-source-context-out inner evaluation on source contexts only.

### 2.3 Sequence-calibrated transfer (SACT)

Partner-sequence distance is normalized unit-cost Levenshtein distance,

`d_seq(i,j) = Lev(q_i,q_j) / max(|q_i|,|q_j|)`.

The frozen SACT implementation uses raw calibration mean-squared error,

`d_SACT(t,s) = mean_{m in A} (y_t(m)-y_s(m))^2`.

For candidate `(tau,beta)`, source weights satisfy

`log w_s = -d_SACT(t,s)/tau - beta*d_seq(t,s)`,

followed by stable softmax normalization and weighted source-landscape averaging. The frozen grid is `tau in {0.1,1,10,100}` and `beta in {0,0.5,1,2,4,8,16}`.

The centered ACST distance and raw SACT distance are retained because they are the numerical semantics used by the frozen historical scorers. The standalone reference implementation regression-locks this distinction; changing it would define a new prospective method version rather than a documentation correction.

### 2.4 Source-only reliability gate

Using source contexts only, RA-SACT constructs pairwise sequence distance `D_seq` and response-landscape distance `D_land = 1 - Spearman(y_i,y_j)`. Spearman correlation is computed between the upper triangles, and a one-sided Mantel permutation test with 5,000 permutations evaluates whether the association is positive. Sequence transfer is eligible only when `rho > 0` and `p < 0.05`.

### 2.5 Conservative expert decision

If the reliability gate is ineligible, RA-SACT returns ACST exactly. If the gate is eligible, source-only inner evaluation compares the best ACST and SACT candidates. SACT is selected only if its inner score is strictly greater; exact ties return ACST. Thus sequence use requires both source-level statistical eligibility and source-only predictive usefulness.

### 2.6 Evaluation regimes

JUN/bZIP provides the sequence-helpful development regime. The frozen protocol uses 12 calibration mutations and a disjoint evaluation set over six frozen folds.

MYO3 SH3 provides a sequence-harmful development regime. The sequence channel is compared against the matched experimental-only selector under the frozen outer-fold design.

For independent confirmation, a non-sensitive human cyclin docking dataset from Örd et al. (2025) was prospectively frozen before target outcome access. SCAPER was fixed as the mutable background and B3 as the target cyclin. The all-context intersection contained 245 substitutions. Twelve source-derived calibration variants were selected without B3 evaluation access, leaving 233 disjoint evaluation variants across 13 residue positions. The scoring workflow mechanically verified ancestry of both the frozen V49 method and the preregistration before target evaluation.

### 2.7 Reproducibility and leakage controls

All scientific thresholds, folds, candidate grids, calibration budgets and metrics were frozen before the final diagnostic and independent-confirmation analyses. The original protected final holdout used elsewhere in the broader research programme was not opened for V49 development, ablation, or the independent confirmation.

The standalone implementation `src/v49_ra_sact_reference.py` exposes the frozen source-only fitting and unseen-target prediction policy. Exact-regression tests compare sequence distances, ACST predictions, SACT predictions, the Mantel gate, candidate selection and final predictions against archived V25/V36/V49 behaviour.

## 3 Results

### 3.1 Sequence-aware transfer is useful in JUN/bZIP

RA-SACT reaches macro Spearman `0.6309003079` versus `0.6152611202` for ACST, an improvement of `+0.0156391877`. The paired bootstrap 95% confidence interval for the difference is `[0.0081278630,0.0239528341]`, and RA-SACT wins on 34 of 52 held-out partner identities. The source-only gate is eligible in all six folds and the sequence-aware expert is selected in all six folds.

Frozen ablations indicate that most of the gain is associated with the sequence channel: sequence-only transfer reaches `0.6285874740`, whereas calibration-only transfer reaches `0.6128066686`.

### 3.2 RA-SACT avoids negative transfer in MYO3 SH3

RA-SACT rejects sequence transfer in all four frozen SH3 folds and exactly reproduces the experimental-only SIMPLE_SELECTOR at macro Spearman `0.7661099865`. Historical always-on SACT reaches `0.7587466262`, a difference of `-0.0073633603` relative to the fallback, with paired 95% CI `[-0.0116776316,-0.0031207827]`. Sequence-only transfer is worse still (`0.7562879555`; difference `-0.0098220310`, 95% CI `[-0.0182651189,-0.0011470985]`).

The result therefore exercises the intended protective branch: when source data do not support sequence reliability, the final method does not force the auxiliary sequence cue.

### 3.3 Prospective cyclin/SCAPER confirmation exercises the protective branch independently

The preregistered cyclin/SCAPER dataset passes qualification with 245 complete substitutions across 11 cyclin contexts. The source-only reliability statistic is `rho=0.0737910139` with one-sided Mantel `p=0.2881423715`, making the sequence channel ineligible before target outer scoring.

RA-SACT consequently returns ACST exactly at target B3 Spearman `0.8579108844`. The conservative residue-position block 95% CI is `[0.7009344892,0.9147948672]`. The rejected sequence-aware SACT expert reaches `0.7843338153`. This prospectively confirms the conservative fallback behaviour on an orthogonal motif-level system, although it does not provide a second positive sequence-aware gain.

### 3.4 Retrospective KRAS stress test

A separately labelled six-partner KRAS analysis applies the frozen V49 policy to a previously established high-confidence cohort. Because KRAS had appeared earlier in the project history, this analysis is treated as retrospective stress-test evidence rather than pristine validation. The source-only gate is ineligible in all six held-out-partner folds, so RA-SACT equals ACST exactly at macro Spearman `0.7301910344`. Always-on SACT reaches `0.7319669789`; the difference from ACST is `+0.0017759445` with paired 95% CI `[-0.0114790499,+0.0134739205]`. Thus KRAS does not show a reliable suppressed sequence opportunity, but it extends the observed conservative-routing behaviour to another interaction family.

### 3.5 Frozen mechanism ablations and reference integrity

The frozen mechanism-ablation workflow passes all ten predefined reproduction/sealing checks. In JUN, RA-SACT, always-on SACT and the gate-removed arm are identical because every fold selects the sequence-aware path. In SH3, RA-SACT equals the experimental-only fallback exactly, whereas always-on and sequence-only transfer are significantly worse.

A historical SH3 audit-helper discrepancy was traced to transcription of an older calibration-weight operator and corrected for verification only. The repair did not alter V49 predictions, gates, folds, thresholds, candidate grids, budgets or metrics. A subsequent reference-equivalence audit confirmed byte-equal historical predictions for all eight SH3 targets.

## 4 Discussion

RA-SACT addresses a narrow but practically relevant transfer regime: several sibling interaction contexts have measured mutation landscapes, whereas a new context can only be sparsely calibrated. The experiments support an asymmetric interpretation of sequence information. In JUN/bZIP, sequence-aware transfer is useful and RA-SACT preserves a statistically supported gain. In MYO3 SH3, always-on sequence weighting produces negative transfer, and RA-SACT avoids that failure by returning the experimental-only predictor exactly. The prospectively frozen cyclin/SCAPER experiment independently confirms this protective branch, and the retrospective KRAS stress test shows the same conservative rejection behaviour across a third family.

The contribution should not be interpreted as a new general protein-modeling primitive. ProteinNPT, FSFP, METALIC and PRIMO already establish label-scarce and few-shot protein-fitness adaptation (Notin et al., 2023; Zhou et al., 2024; Beck et al., 2025; Teufel et al., 2025), while multi-source DMS transfer predates RA-SACT (Chen et al., 2023). Recent 2026 work further expands mutation-aware few-shot transfer and protein-fitness landscape prediction, including TransE-MDTI and Cerebra-Epistasis. Generic source selection, expert gating and negative-transfer avoidance are also long-standing transfer-learning ideas.

The potentially distinctive element is instead the full operational combination: complete sibling-context mutation landscapes, a wholly unseen target context with tiny calibration, a source-only test of whether partner sequence is a reliable transfer cue, and exact reversion to a matched experimental-only predictor when that cue is unsupported, all under strict target outer-score isolation. Our literature review did not identify an exact formulation collision, but this cannot certify worldwide novelty.

The strongest limitation is generality. Positive sequence-aware evidence is concentrated in JUN/bZIP. The independent cyclin/SCAPER result confirms fallback/protection but not a second positive sequence gain; its mutable object is a 13-residue docking motif, and preregistered canonical full-length cyclin sequences were used rather than exact truncated assay constructs. The retrospective KRAS analysis also does not add a significant positive sequence-transfer effect. A future prospectively defined full-protein family in which the sequence branch activates would strengthen generality, but such work should be treated as replication rather than permission to retune V49 on the current evidence.

A second limitation is that ACST and SACT retain different historical calibration-distance definitions. This is now documented and regression-locked but was inherited from the frozen development path rather than derived from a single unified theoretical objective. A future method version could prospectively revisit that choice; changing it retrospectively would compromise the current freeze.

Overall, RA-SACT provides a simple, auditable policy for deciding when an auxiliary partner-sequence cue should be trusted in low-shot sibling-context landscape completion. Its value lies in conditional use of sequence transfer rather than universal sequence weighting.

## 5 Data availability

All biological measurements analysed in this work come from previously published public datasets. Dataset provenance, cryptographic hashes and workflow identifiers are recorded in the project repository and reproduction guide. The independent cyclin/SCAPER confirmation uses data associated with Örd et al. (2025), Nature Communications 16:7622, DOI `10.1038/s41467-025-62765-z`, including the public Mendeley Data archive version 4, DOI `10.17632/bs54ny7ns2.4`.

The original protected final holdout used elsewhere in the broader research programme was not opened for V49 development, model selection, ablation, or the independent confirmation reported here.

## 6 Code availability

The frozen implementation, reference module, exact-regression tests, evidence workflows and submission evidence package are preserved in the project repository. The compact dataset-agnostic reference implementation is `src/v49_ra_sact_reference.py`. A final immutable release/tag should be cited in the submitted version after author/domain-expert literature sign-off and final manuscript freeze.

## 7 Funding

[Insert funding statement or “No specific funding was received for this work,” as appropriate and factually correct.]

## 8 Conflict of interest

[Insert conflict-of-interest statement after author confirmation.]

## 9 Author contributions

[Insert CRediT-style author contributions after confirming all authors and contributions.]

## 10 Acknowledgements and AI-use disclosure

Generative AI tools, including OpenAI ChatGPT, were used as research-assistance tools for literature-search triage, code/documentation drafting, consistency checking, figure-packaging assistance and language editing. AI tools were not treated as authors or primary evidence sources. Scientific claims, numerical results and provenance were checked against the frozen repository evidence and cited primary literature. The submitting author(s) remain responsible for the manuscript, code and interpretation. This disclosure should be retained or adapted to the journal’s current policy and repeated in the cover letter.

## References

Beck J, Surana S, McAuliffe M, et al. METALIC: Meta-Learning In-Context with Protein Language Models. ICLR. 2025.

Chen [authors to verify]. Learning protein fitness landscapes with deep mutational scanning data from multiple sources. Cell Systems. 2023;14:706–721.e5. doi:10.1016/j.cels.2023.07.003.

Notin P, Weitzman R, Marks DS, Gal Y. ProteinNPT: Improving Protein Property Prediction and Design with Non-Parametric Transformers. NeurIPS. 2023.

Örd M, Winters MJ, Subbanna MS, et al. High-throughput investigation of cyclin docking interactions reveals the complexity of motif binding determinants. Nature Communications. 2025;16:7622. doi:10.1038/s41467-025-62765-z.

Teufel F, Kollasch AW, Huang Y, Winther O, Yang KK, Notin P, Marks DS. Few-shot Protein Fitness Prediction via In-context Learning and Test-time Training. arXiv:2512.02315. 2025.

Wang W, Yu Z, Yang E, et al. From single-sequence structure prediction to protein fitness landscape through a composable, epistasis-aware mutation atlas. bioRxiv. 2026. doi:10.64898/2026.09.24.753701.

Zhou Z, Zhang L, Yu Y, et al. Enhancing efficiency of protein language models with minimal wet-lab data through few-shot learning. Nature Communications. 2024;15:5566. doi:10.1038/s41467-024-49798-6.

[Add and verify remaining references from `docs/V49_SYSTEMATIC_LITERATURE_REVIEW_PASS1_20261011.md`, `docs/V49_SYSTEMATIC_LITERATURE_REVIEW_PASS2_20261011.md`, and `docs/V49_SYSTEMATIC_NOVELTY_REVIEW_20261012.md` before formal submission; keep total <=50.]