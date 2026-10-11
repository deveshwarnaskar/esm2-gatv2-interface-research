# RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion

**Draft status:** publication-preparation draft derived only from the frozen V49 architecture, evidence, novelty-audit, reproduction, limitation, claim-boundary, mechanism-ablation and implementation-consistency records. This draft does not reopen architecture search and does not authorize post-outcome tuning.

## Abstract

Protein mutation-response measurements can be expensive to repeat across many related interaction partners or experimental contexts. We study a low-shot transfer setting in which complete mutation-response landscapes are available for several sibling contexts, while only a small calibration panel is revealed for a previously unseen target context and the remaining target landscape must be ranked or predicted. We introduce **Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)**, a non-parametric transfer policy that first builds a strong experimental-only calibrated-transfer predictor and then asks, using source contexts only, whether partner-sequence distance is a reliable guide to response-landscape similarity. Sequence-aware transfer is permitted only when a one-sided source-only Mantel test supports that relationship and inner source-only model selection strictly favors the sequence-aware expert; otherwise RA-SACT returns the matched experimental-only predictor exactly. In the historical JUN/bZIP executable, the sequence gate was eligible in all six outer folds and RA-SACT improved macro Spearman from 0.6153 to 0.6309, with a paired 95% confidence interval for the gain of [0.00813, 0.02395] and wins on 34 of 52 held-out partner identities. A post-hoc protocol-fidelity audit identified a discrepancy between the frozen JUN prose specification and the inherited historical SACT calibration operator; executing the literal centered calibration formula written in the freeze changed the predictions but retained all four frozen JUN pass criteria (Spearman 0.6295; gain 0.01425; 95% CI [0.00555, 0.02319]; 36/52 wins). In MYO3 SH3, where always-on historical sequence transfer had previously reduced performance, the gate was ineligible in all four outer folds and RA-SACT exactly reproduced the stronger experimental-only selector at Spearman 0.7661. In a prospectively frozen Rockefeller C144 antibody-escape confirmation, the source-only gate again rejected sequence transfer before target outer scoring and RA-SACT returned ACST exactly, achieving Spearman 0.4109 with a position-block-bootstrap 95% confidence interval of [0.3316, 0.4883] without post-score tuning. These results support a narrow conclusion: sequence-informed transfer can help in some partner families but can also cause negative transfer, and a source-only reliability policy can preserve the helpful regime while conservatively falling back when the sequence relationship is unsupported. The work is presented as a potentially distinctive access regime and conservative transfer policy, not as a new neural-network primitive, a universal protein-fitness predictor, or a claim of byte-identical historical implementation across all systems.

## 1. Introduction

Mutation effects are often measured under multiple related biological contexts, such as different interaction partners or assay conditions. A practical question is whether previously measured mutation landscapes can reduce the amount of target-specific data required when a new partner or context is encountered. The setting considered here deliberately differs from generic zero-shot mutation scoring: the mutable protein is fixed, multiple sibling/context mutation-response landscapes are already available, and a small target-specific calibration panel can be measured before predicting the rest of the target landscape.

The central difficulty is **negative transfer**. A context representation that is useful in one partner family may be uninformative or harmful in another. In this project, partner-sequence distance improved transfer in JUN/bZIP but an always-on sequence-aware successor was worse than a simpler calibrated-transfer selector in MYO3 SH3. That failure motivated a policy-level question: can source data determine whether a sequence prior is trustworthy before held-out target evaluation outcomes are examined?

RA-SACT addresses that question with a conservative two-barrier design. First, a source-only reliability gate tests whether pairwise partner-sequence distances are positively associated with pairwise response-landscape distances. Second, even when the sequence channel is statistically eligible, source-only inner model selection must show that the best sequence-aware candidate strictly outperforms the best experimental-only candidate. If either barrier fails, the final predictor is exactly the matched experimental-only calibrated-transfer predictor.

The contribution should be read narrowly. K-nearest-neighbor transfer, softmax weighting, sequence similarity, few-shot fitness prediction, support/query adaptation, source selection, gating, and negative-transfer avoidance all have substantial prior art. The potentially distinctive aspect is the complete **access regime + reliability policy + prospectively controlled evidence**: complete sibling-partner mutation landscapes, a wholly unseen partner/context, a tiny target-specific calibration panel, completion of the remaining target landscape, and a source-only rule that conditionally admits a sequence prior with exact experimental-only fallback.

## 2. Problem setting

For one mutable protein, let source contexts or partners be `s in S`, each with a complete or matched-complete mutation-response vector

`y_s = [y_s(m_1), ..., y_s(m_M)]`.

For a new target context `t`, only a small calibration subset `A` of mutations and outcomes `y_t[A]` is exposed. The evaluation set `E` is disjoint from `A`, and the task is to predict or rank `y_t[E]`.

When available, each source context has partner sequence `q_s` and the target has sequence `q_t`. Target evaluation outcomes are forbidden from gating, calibration design, candidate selection, or hyperparameter selection.

The final architecture is deliberately non-parametric. ESM-2, GATv2, RFdiffusion, ProteinMPNN, and other model families were explored elsewhere in the research program, but they are not components of the frozen V49 predictor and are therefore not presented as part of the final method.

## 3. Methods

### 3.1 Experimental-only calibrated transfer: ACST

RA-SACT is anchored by an experimental-only calibrated-transfer family. For source `s`, target `t`, and target calibration mutations `A`, centered calibration mismatch is

`d_cal,centered(t,s) = mean_{m in A} ((y_t(m)-mean(y_t[A])) - (y_s(m)-mean(y_s[A])))^2`.

The frozen ACST/SIMPLE_SELECTOR family contains:

- consensus source mean;
- nearest calibrated source;
- KNN source averaging with `k in {2,3,5,10}`;
- softmax calibration weighting with scale `{0.1,1,10,100}`;
- ridge combination with `lambda in {0.01,0.1,1,10,100}`.

Candidate selection occurs only inside the outer-training source contexts by leave-one-training-context-out pseudo-target evaluation using the frozen primary Spearman metric.

### 3.2 Sequence-calibrated transfer: SACT

Partner-sequence distance is normalized unit-cost Levenshtein distance:

`d_seq(i,j) = Lev(q_i,q_j) / max(|q_i|, |q_j|)`.

The V49 freeze describes the canonical SACT candidate `(tau,beta)` as

`log w_s = -d_cal,centered(t,s)/tau - beta*d_seq(t,s)`,

followed by a numerically stable softmax over sources, and

`y_hat_t = sum_s w_s y_s`.

The frozen grid is:

- `tau in {0.1,1,10,100}`;
- `beta in {0,0.5,1,2,4,8,16}`.

`beta > 0` means that partner-sequence distance actively influences source weighting. SACT candidates are selected with leave-one-training-context-out, outer-training-only logic.

#### Historical implementation-fidelity disclosure

A post-hoc consistency audit found that the historical development executables were not byte-equivalent to this one prose formula across all systems:

- the historical JUN V36/V49 executable used **uncentered/raw** support MSE, `mean((y_t[A]-y_s[A])^2)`, with the divisor form `-d_cal/tau`;
- the historical SH3 V37 executable used the centered V26 calibration MSE but treated the first coordinate as a **multiplier**, `-kappa*d_cal`, rather than a divisor;
- the prospective Rockefeller scorer used the centered calibration MSE and the canonical divisor form written above.

These discrepancies are preserved rather than normalized after outcome access. Historical development metrics below are reported from the archived executable paths. A separate literal-freeze sensitivity audit re-ran JUN with centered V25 calibration MSE and the same frozen folds, grid, gate, selection, tie rules and metrics. It changed the predictions but retained every frozen JUN R1 decision criterion. For any new prospective use, the paper-facing canonical definition is the centered/divisor formulation unless another protocol is frozen before outcome access.

### 3.3 Source-only reliability gate

RA-SACT does not assume that sequence similarity predicts response-landscape similarity. For each outer fold, only source/training contexts are used to construct:

`D_seq(i,j) = d_seq(i,j)`

and

`D_land(i,j) = 1 - Spearman(y_i,y_j)`.

The upper triangles of these matrices are correlated with Spearman correlation `rho`. A one-sided Mantel permutation test jointly permutes source labels in `D_seq`, using exactly 5,000 permutations and `alpha = 0.05`. Sequence transfer is eligible only if

`rho > 0` **and** `p_one_sided < 0.05`.

The frozen development-fold deterministic seed is `20261010 + fold_index`.

### 3.4 Final regime-adaptive policy

If the source-only gate is ineligible, RA-SACT returns ACST exactly:

`RA-SACT(t) = ACST(t)`.

If the gate is eligible, training-only inner selection compares the best frozen SACT candidate against the best matched ACST candidate. SACT is used only when its best inner score is **strictly greater** than the best ACST inner score; exact ties return ACST.

Sequence information therefore crosses two barriers before it can alter the target prediction:

1. source-only statistical eligibility;
2. source-only predictive usefulness relative to ACST.

## 4. Experimental design and leakage control

The architecture and decision rules were frozen before the protected outer outcomes used for confirmation. Target evaluation outcomes are excluded from gating and candidate selection. The original protected PINDER holdout remains sealed and was not opened for V49 development or debugging.

The canonical historical V49 R1 reproduction is pinned to GitHub Actions run `38077871933`, artifact `v49-final-integrity-confirmation` (artifact ID `11679098782`). The canonical Rockefeller repaired one-shot confirmation is run `38081174918`, job `114298226411`, artifact `final-rockefeller-v49-one-shot-repair` (artifact ID `11680272398`). The Rockefeller workflow records a pre-outcome correction of a transcribed representation-hash defect; the scientific scorer and scorer tests were required to remain byte-for-byte unchanged relative to the frozen implementation commit.

The post-hoc JUN preregistration/implementation consistency audit is pinned to Actions run `38138146294`, job `114466197681`, artifact `v49-jun-centering-consistency-audit` (artifact ID `11702212245`, SHA-256 `4f90dc7902038717ef340100b9e46819efbf62551706c02b0ab84472450d6c25`). It did not modify the historical freeze, historical scorer, folds, grids, thresholds or protected holdout.

No post-score tuning is permitted. A faithful reproduction either reproduces the historical frozen result or records a discrepancy/integrity failure. A discovered specification/executable mismatch is reported as such and audited separately rather than silently repaired after outcome access.

## 5. Results

### 5.1 JUN/bZIP: sequence-helpful regime

JUN/bZIP contains 52 partner contexts and 294 complete mutation features. Each held-out target uses 12 calibration mutations and 282 disjoint evaluation mutations.

#### Historical executed result

The source-only gate was eligible in `6/6` outer folds and the sequence-aware expert was selected in `6/6` folds. The historical V36-inherited executable achieved macro Spearman `0.6309003079`, compared with ACST `0.6152611202`. The paired 95% confidence interval for the improvement was `[0.0081278630, 0.0239528341]`, and RA-SACT won on `34/52` held-out partner identities.

#### Literal freeze-wording sensitivity audit

Replacing only the historical raw JUN calibration mismatch with the centered V25 mismatch written in the V49 freeze, while holding all other frozen choices fixed, yielded:

- macro Spearman `0.6295146162`;
- ACST macro Spearman `0.6152611202`;
- mean gain `+0.0142534961`;
- paired 95% confidence interval `[+0.0055482403, +0.0231890106]`;
- `36/52` wins over ACST;
- gate eligible `6/6` folds;
- sequence-aware expert selected `6/6` folds.

All four frozen JUN R1 decision checks remained **PASS**. However, `0/52` target predictions were byte-identical to the historical executable and the macro Spearman changed by `-0.0013856916`. The discrepancy is therefore substantive for exact reproduction even though it does not reverse the JUN decision.

The supported positive result is consequently a robustness statement at the policy/decision level, not a claim that the freeze prose and historical JUN executable were identical.

### 5.2 MYO3 SH3: sequence-harmful regime

MYO3 SH3 uses eight partner contexts with a frozen four-fold outer evaluation. The target calibration budget is 19 amino-acid measurements at one anchor site, with 52 disjoint evaluation sites.

A historical always-on V37 SACT checkpoint reached approximately `0.758747` Spearman compared with `0.766110` for the simple calibrated selector. V37 used the first SACT coordinate as a calibration multiplier rather than the divisor notation later written generically in the V49 freeze. In V49, however, the source-only gate was ineligible in `4/4` folds. RA-SACT therefore reproduced the V26 SIMPLE_SELECTOR predictions exactly at Spearman `0.7661099865`, so the SACT parameterization discrepancy cannot alter the final SH3 V49 output.

The frozen mechanism ablation further showed that always-on historical SACT was worse than the experimental-only fallback by `-0.0073633603` Spearman, with 95% CI `[-0.0116776316, -0.0031207827]`.

This is the negative-transfer protection branch: the final policy does not force a sequence prior into a regime where source evidence does not support it.

### 5.3 Prospective Rockefeller C144 confirmation: external fallback behavior

The prospective Rockefeller confirmation used seven qualified antibody contexts, with target `C144` chosen before target outcome access and six complete source contexts. The target calibration budget was 19 labels, and evaluation covered 1,927 mutations over 174 RBD positions.

Before target outer scoring, the source-only gate produced `rho=-0.0071428571` and one-sided `p=0.4093181364`, so the sequence channel was ineligible. The selected expert was ACST `KNN(k=2)`. RA-SACT consequently equaled ACST exactly, achieving Spearman `0.4108744338` and centered RMSE `0.1045070550`; the RBD-position block-bootstrap 95% confidence interval for RA-SACT Spearman was `[0.3315702976, 0.4883030476]`, and top-50 overlap was `0.68`.

The prospective Rockefeller scorer used the centered/divisor SACT definition, but SACT was not selected. The confirmation therefore supports the **protective fallback behavior**, not an external RA-SACT-over-ACST performance gain. There was no post-score tuning, and the original protected PINDER holdout remained sealed.

## 6. Evidence synthesis

The final evidence is asymmetric by design.

- JUN/bZIP provides positive evidence that sequence-aware calibrated transfer can improve ranking when a source-only sequence/landscape relationship is reliable. That policy-level conclusion survives a literal-freeze centered-calibration sensitivity audit, although the exact historical and literal predictions differ.
- MYO3 SH3 provides evidence that always-on sequence transfer can hurt and that the frozen gate suppresses that harm by exact fallback; the historical SACT parameterization discrepancy is irrelevant to the final SH3 output because SACT is never admitted.
- Rockefeller C144 prospectively confirms the fallback decision in a separate external context without outcome-driven retuning.

The strongest supported architecture-level conclusion is therefore not that sequence information universally improves transfer, nor that a single byte-identical SACT formula generated every historical checkpoint. It is that a conservative, source-only reliability policy can preserve a helpful sequence-aware regime while refusing the sequence channel when the relationship is unsupported.

## 7. Relationship to prior work and novelty boundary

The surrounding literature is crowded. The project audit identifies ProteinNPT, METALIC, PRIMO, SynFit, FSFP, multi-source DMS transfer, collaborative-filtering protein methods, modern PPI mutation predictors, and generic source-selection/gating methods as important neighboring work. These neighbors remove any broad claim to novelty in few-shot fitness prediction, support/query adaptation, multi-partner modeling, DMS transfer, collaborative filtering, mixture/gating, sequence-similarity priors, or target-aware source selection.

No direct formulation collision was identified in the current two-pass audit for the full combination of: a fixed mutable protein; complete sibling-partner mutation landscapes; a wholly unseen partner/context; a tiny target-specific calibration panel; prediction of the remaining target landscape; and a source-only reliability rule that conditionally admits a sequence prior with exact experimental-only fallback.

Accordingly, the manuscript should describe the contribution as a **potentially distinctive access regime and conservative regime-adaptive transfer policy with prospectively controlled cross-regime evidence**. It should not use language such as `first ever`, `globally unique`, `unprecedented`, or `worldwide novelty proven` without a stronger conventional systematic review and external expert assessment.

## 8. Limitations

First, the demonstrated positive sequence-aware gain is concentrated in JUN/bZIP. SH3 and Rockefeller both rejected the sequence channel; this supports regime dependence rather than universal sequence benefit.

Second, Rockefeller confirms fallback behavior rather than superiority over ACST. Because the source-only gate rejected sequence transfer, the RA-SACT-minus-ACST performance difference is exactly zero by construction.

Third, a genuine preregistration/implementation discrepancy exists in the historical development record. The V49 freeze writes a centered/divisor SACT formula, whereas the inherited JUN V36 executable uses raw calibration MSE and historical SH3 V37 uses a calibration multiplier. The JUN literal-freeze audit retained all frozen R1 pass criteria, and the SH3 discrepancy cannot affect final predictions because the gate is always ineligible, but exact historical reproduction requires the archived executable definitions. This is a reproducibility limitation and must remain disclosed.

Fourth, the reliability gate is empirically motivated rather than a new statistical theorem. Mantel testing, source selection, sequence similarity, KNN-style transfer, few-shot learning, matrix completion, mixture/gating, and negative-transfer avoidance predate this work.

Fifth, the validated sequence representation is simple normalized Levenshtein distance. An ESM-2 replacement did not establish a robust SH3 upgrade, so no claim is made that language-model embeddings are a universally better partner representation.

Sixth, the evaluated systems are heterogeneous and their score magnitudes are not directly comparable. JUN, SH3, and Rockefeller differ in biological response type, number of contexts, mutation geometry, and evaluation structure.

Seventh, the current reference implementation is research code distributed across historical experiment scripts rather than a clean standalone package/API. A packaging refactor must preserve explicitly chosen reference behaviors and must not alter scientific choices using outer outcomes.

Finally, publication novelty is not certified. The exact-mechanism audit is conservative and found no direct collision for the complete formulation, but nearby work is substantial. Two targeted literature-review passes reduce but do not eliminate the need for bibliography-level verification and external domain review before submission.

## 9. Discussion

The most useful lesson from the V49 development history is that adding an apparently informative biological prior is not automatically beneficial. In JUN/bZIP, partner sequence contains transfer-relevant structure beyond target calibration alone. In SH3, forcing a sequence-aware expert decreases rank performance. The architecture therefore treats the sequence prior as a conditional resource rather than a mandatory feature.

The implementation-consistency audit adds a second lesson: policy-level evidence and byte-level reproducibility are not interchangeable. The historical JUN execution and the literal centered formula in the freeze produce different target predictions, yet both satisfy the same frozen JUN decision gate. The correct scientific response is therefore to preserve both records, disclose the discrepancy, and avoid retroactively replacing the historical result with the cleaner-looking formulation.

This design favors auditability over complexity. The final method does not depend on a large learned neural architecture and does not claim to replace modern protein language or structure models. Its purpose is narrower: given a set of already measured sibling landscapes and a tiny amount of target calibration data, decide conservatively whether an auxiliary sequence cue is trustworthy for transfer.

The prospective Rockefeller result is important precisely because it did not produce a sequence-aware gain. The frozen source-only gate rejected the sequence channel before target outer scoring, and the policy fell back exactly to ACST. That behavior is consistent with the architecture's stated objective of avoiding unsupported transfer rather than forcing improvement in every regime.

Future work should focus on validation and packaging rather than post-hoc architecture search on the same outcomes. Appropriate next steps include a standalone reference implementation that explicitly distinguishes the canonical prospective formula from archived historical reproduction modes, publication figures generated only from committed frozen results, per-context heterogeneity reporting, and any new calibration-budget analyses only under prospectively defined rules that do not use the Rockefeller outer outcomes for tuning.

## 10. Conclusion

RA-SACT formalizes a low-shot partner-calibrated mutation-landscape completion setting in which complete sibling-context landscapes are combined with sparse measurements from an unseen target context. Its core principle is conservative conditional transfer: partner sequence can influence the prediction only when source-only evidence supports that relationship and source-only selection shows a strict advantage over the matched experimental baseline; otherwise the method returns the experimental-only predictor exactly.

Across the frozen evidence, this policy retained a measurable sequence-aware gain in JUN/bZIP, removed a previously observed sequence-transfer penalty in MYO3 SH3, and prospectively reproduced fallback behavior on Rockefeller C144 without post-score tuning. The post-hoc fidelity audit shows that the JUN policy-level conclusion survives the literal centered formula written in the freeze even though the exact predictions differ from the historical executable. These results support a narrow publication claim centered on regime-adaptive reliability and negative-transfer avoidance in this access regime, while leaving broad novelty, universal generalization, superiority claims, and exact historical formula uniformity explicitly unresolved.

## Reproducibility and claim-control notes

Canonical frozen inputs, workflow IDs, artifact identifiers, hashes, expected metrics, and non-retuning rules are recorded in `docs/V49_REPRODUCTION_GUIDE_20261011.md`. The preregistration/implementation discrepancy and sensitivity audit are recorded in `docs/V49_PREREG_IMPLEMENTATION_CONSISTENCY_AUDIT_20261011.md` and `results/v49_jun_centering_consistency_20261011/summary.json`. The frozen mechanism ablation is recorded in `docs/V49_FROZEN_MECHANISM_ABLATION_RESULT_20261011.md`. The final manuscript claim boundary is recorded in `docs/V49_PAPER_CLAIM_BOUNDARY_20261011.md`. The exact-mechanism novelty audit and two targeted literature passes are preserved in the repository. The protected original PINDER holdout remains sealed.
