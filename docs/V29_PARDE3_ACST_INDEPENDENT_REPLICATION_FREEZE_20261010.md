# V29 ParE3/ParD3 ACST independent replication — frozen protocol — 2026-10-10

**Status: FROZEN BEFORE V29 OUTER SCORING. Novelty claim: NONE. Protected original project final holdout remains sealed.**

## Purpose
Test the simplified V27 Adaptive Calibrated Sibling Transfer (ACST) mechanism on a fourth independent protein-interaction system using ParE3 toxin single-mutant fitness landscapes measured across ParD3 antitoxin-mutant backgrounds from Ding et al., Nature Ecology & Evolution 2022, DOI `10.1038/s41559-022-01688-0`.

## Base checkpoint
Start from authoritative V28 head `9e0b4907547dae0f819ac7ae995a2443c3395225`. Preserve all V19 negatives, V20–V28 results, PR #5, PR #6 and V8. Do not open the protected project final holdout.

## Frozen source
Pin public source repository `ddingding/coevolution_mechanism` at commit `4a03f7a105a2606e812dd8a4fa88272519ddab86`.
Use only files under:
`data/2bayesian_inference_output/toxin_singles_in_at_bgs/high_antitoxin/`
matching `t_singles_in_at_bg_*_high_expression.csv`.

The source-authored Bayesian output defines `mean_fit` as the mean posterior growth rate relative to the antitoxin single mutant in that sample. Preserve that phenotype semantic; do not call it affinity, Kd or ddG.

## Score-blind source audit
Exactly **36** high-antitoxin ParD3 mutant-background files are present. Every file contains finite `mean_fit` values and no duplicate `aa_mut` mutation identity. Their shared mutation-key intersection contains 2,033 entries over 102 toxin positions. Prospectively exclude the 102 source `_` stop-state rows and retain only canonical amino-acid substitutions matching `[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]` with WT != mutant. The resulting frozen common cohort is exactly **1,931 canonical substitutions over 102 positions**. If implementation does not reproduce these counts, STOP before scoring.

## Outer protocol
Use **36 leave-one-antitoxin-background-out outer folds**. In each fold the other 35 background landscapes are the only source landscapes available for probe ranking and expert selection. The held-out background is not used before its fixed calibration values are requested.

## Calibration access
Freeze the held-out-background measurement budget at exactly **19 individual toxin substitutions**, matching V23/V28 practical measurement count. Rank all 1,931 candidate probes by cross-training-background variance of `mean_fit` using only the 35 outer-training backgrounds; ties resolve by deterministic mutation-key order. Take the top 19. Exclude those probes from outer evaluation, leaving exactly **1,912 unmeasured substitutions** per held-out background.

## ACST expert family
Reuse the exact V27 component and expert family unchanged:
- CONSENSUS
- NEAREST
- KNN k={2,3,5,10}
- SOFTMAX tau={0.1,1,10,100}
- FULL_RIDGE lambda={0.01,0.1,1,10,100}

Similarity is the existing centered calibration MSE. No ESM, ProteinMPNN, structural feature, LLRC/SVD term, new hyperparameter or outcome-driven expert may be added.

## Inner selection
Select exactly one expert/hyperparameter per outer fold by leave-one-training-background-out inner validation. Every inner split recomputes its own top-19 variance probes using only the remaining 34 source backgrounds, consumes only those 19 pseudo-target values, and scores the remaining 1,912 substitutions. Primary inner objective is macro Spearman. Existing deterministic expert order breaks exact ties.

## Outer metrics
Primary: Spearman rank correlation across the 1,912 unmeasured substitutions for each held-out background, then equal-weight macro over all 36 backgrounds. Baseline: zero-target-data mean sibling-background CONSENSUS computed from the same 35 outer-training landscapes. Secondary: centered RMSE and top-50 overlap, reported descriptively.

## Uncertainty
Use 20,000 bootstrap repeats, seed `20261010`, resampling the **36 held-out background identities** with replacement. Report ACST, CONSENSUS and paired ACST-CONSENSUS macro Spearman distributions. The held-out partner/background identity is the generalization unit; individual mutations are not treated as independent biological replicates.

## Frozen strict PASS gate
V29 is a strict ParE3/ParD3 ACST replication PASS only if all hold:
1. ACST 95% bootstrap lower bound > 0.
2. ACST-CONSENSUS paired 95% bootstrap lower bound > 0.
3. ACST beats consensus on at least **22/36** held-out backgrounds (>=60%).
4. Exactly 19 calibration substitutions and 1,912 evaluation substitutions are consumed per outer fold with zero overlap.
5. Source commit, 36-background, 1,931-canonical-substitution and 102-position invariants pass.
6. Protected original final holdout remains sealed.

If criteria 2 or 3 fail, preserve the result without changing calibration budget, probe rule, phenotype preprocessing, expert family, split, metric or threshold. This experiment tests low-shot contextual mutation-landscape completion; it does not establish architectural novelty by itself.
