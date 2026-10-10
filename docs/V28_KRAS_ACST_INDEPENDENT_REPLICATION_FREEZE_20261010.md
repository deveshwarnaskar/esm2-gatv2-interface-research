# V28 KRAS ACST independent replication — frozen protocol — 2026-10-10

**Status: FROZEN BEFORE V28 OUTER SCORING. Novelty claim: NONE. Protected original project final holdout remains sealed.**

## Purpose
Test whether the V27 Adaptive Calibrated Sibling Transfer (ACST) mechanism transfers to a third independent repeated-partner family: KRAS binding landscapes from Weng et al., Nature 2024, DOI `10.1038/s41586-023-06954-0`.

## Base checkpoint
V27 authoritative head: `f1218c38569d89c3c6b9065f70e09f0ec3fe211a`. V23–V27, V19 negatives, PR #5, PR #6 and V8 remain preserved.

## Frozen source
Use only Weng Supplementary Table 4 processed fitness workbook `supp_table4_fitness.xlsx`, SHA256 `10dd1e5f2c32f1d7dd02c0da514dc12c32084659fe7d7e3f1df702c7eec5a4a3`.
Use the source `fitness` column without relabeling it as affinity or ddG.
Use exactly six canonical 187-aa KRAS partner assays:
`BindingPCA RAF1RBD`, `BindingPCA PIK3CGRBD`, `BindingPCA RALGDSRBD`, `BindingPCA SOS1`, `BindingPCA DARPin K27`, `BindingPCA DARPin K55`.
Exclude abundance, full-length RAF1, and RAF1RBD+GAP from this primary test; they are not additional independent partner identities in the frozen six-context question.

## Frozen cohort
Derive single-amino-acid substitutions by exact Hamming distance 1 from each assay's source WT sequence. Retain only mutation identities measured with finite fitness in all six assays. The score-blind source audit found exactly **2,566 common single substitutions across 171 positions**. Sort mutation keys deterministically by `(position, WT, mutant)` and require those counts exactly.

## Outer protocol
Use six leave-one-partner-out outer folds. In each fold, the five training partner landscapes are the only source landscapes available for probe ranking and expert selection. The held-out partner is never used before its fixed calibration values are requested.

## Calibration access
Freeze the budget at exactly **19 individual held-out-partner mutation measurements** (<1% of the 2,566-mutation landscape), matching the practical measurement count of the successful V23 SH3 one-panel checkpoint.
Rank all 2,566 candidate probes by cross-training-partner fitness variance using only the five outer-training partners; ties resolve by deterministic mutation-key order. Take the top 19. Calibration mutations are excluded from outer evaluation, leaving exactly **2,547** scored mutations per held-out partner.

## ACST expert family
Reuse the V27 component and expert family unchanged: CONSENSUS; NEAREST; KNN k={2,3,5,10}; SOFTMAX tau={0.1,1,10,100}; FULL_RIDGE lambda={0.01,0.1,1,10,100}. Similarity is the existing centered calibration MSE. No ESM, ProteinMPNN, structural feature, LLRC/SVD term, new hyperparameter, or post-result expert is added.

## Inner selection
Select exactly one expert/hyperparameter per outer fold by leave-one-training-partner-out inner validation. Every inner split recomputes its own top-19 variance probes using only its four source partners, consumes only those 19 pseudo-target values, and scores the remaining 2,547 mutations. Primary inner objective is macro Spearman. Deterministic expert order breaks exact ties.

## Outer metrics
Primary: Spearman rank correlation across the 2,547 unmeasured mutations for each held-out partner, then equal-weight macro over six partners. Baseline: zero-target-data mean sibling-partner CONSENSUS computed from the same five outer-training landscapes. Secondary: centered RMSE and top-50 overlap.

## Uncertainty
Use 20,000 bootstrap repeats, seed `20261010`, resampling the six held-out partner identities with replacement. Report ACST, CONSENSUS, and paired ACST-CONSENSUS macro Spearman distributions. Partner is the generalization unit; thousands of correlated mutations are not treated as independent family replicates.

## Frozen PASS gate
V28 is a strict third-family ACST replication PASS only if: (1) ACST 95% bootstrap lower bound > 0; (2) ACST-CONSENSUS 95% bootstrap lower bound > 0; (3) ACST beats consensus on at least 4/6 held-out partners; (4) exactly 19 calibration mutations are consumed per fold with zero calibration/evaluation overlap; (5) source hash/cohort invariants pass; and (6) protected final holdout remains sealed.

If criteria 2 or 3 fail, preserve the result without retuning budget, probe rule, experts, preprocessing, split, metric, or threshold. Such a failure means strict ACST superiority is not established on KRAS; it does not erase prior SH3 evidence.
