# V22 Low-Shot Latent Residual Calibration (LLRC) — frozen protocol — 2026-10-10

**Status: FROZEN BEFORE ANY V22 OUTER SCORE IS READ.**

V20 remains the strong positive cross-partner consensus checkpoint. V21 remains a useful but non-strict sequence-kernel checkpoint. V19 remains negative. PR #5, PR #6, V8, all prior negative/positive checkpoints and the protected original final holdout remain preserved and sealed.

## Goal

Performance first. Prior-art overlap is allowed. No novelty claim is attached to this gate.

V20/V21 show that sibling-partner mutation consensus is strong but leaves partner-specific residuals. V22 changes the access regime deliberately: for a new held-out partner, allow a **small target-specific calibration panel of 6 complete mutation sites (6 x 19 = 114 measurements, about 10.3% of the 1102-mutation landscape)**, infer the held-out partner's low-dimensional residual state, and predict all remaining 52 sites.

This is a low-shot adaptation architecture, not cold-start design.

## Frozen cohort and outer folds

Use exactly the common-complete MYO3/Myo3 SH3 cohort and the same four held-out-partner folds as V20/V21:

- 58 sites
- 8 partners: Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2
- 19 measured non-WT canonical substitutions per site-partner panel
- 8,816 total measurements before calibration/evaluation partitioning
- same official ProteinMPNN P0 prior and source hashes
- dF semantics unchanged

In each outer fold, the two test partners contribute **no outcomes** to model selection, basis construction or anchor selection. For each test partner only its six selected calibration-site panels may be read before predicting the remaining 52 sites.

## Frozen anchor-site selection

For every source-partner set, select exactly **6 anchor sites** using source data only:

1. For each of the 58 sites, compute the mean variance across its 19 candidate substitutions over the source partners.
2. Rank sites by decreasing source-partner variance; break ties by lower site index.
3. Choose the top six sites.

Outer fold: source set = six training partners. The same six anchor site identities are then measured for each of the two outer held-out partners.

Inner leave-one-training-partner-out validation: source set = the other five training partners, anchors are reselected from those five only, and the pseudo-held partner contributes outcomes only at those six anchors for calibration.

## Frozen latent residual model

For a given source set, flatten the 58 x 19 mutation landscape in deterministic site-major/canonical-AA order.

1. `mu_j = mean_t y_tj` is the source-partner consensus teacher.
2. Residual matrix `R_tj = y_tj - mu_j`.
3. Compute exact SVD of R and retain the first `r` right-singular mutation components `B`.
4. For a held-out/pseudo-held target, read its six anchor-site mutation panels, form anchor residuals `y_A - mu_A`, and solve ridge coefficients:
   `c = argmin ||B_A^T c - (y_A-mu_A)||^2 + lambda ||c||^2`.
5. Predict the full mutation landscape `yhat = mu + c^T B`.
6. For each evaluation-site 19-AA panel, standardize `yhat` and frozen ProteinMPNN log P0 within panel and score
   `S = z(yhat) + beta * z(log P0)`.
7. WT receives score 0 and a normalized 20-AA distribution is obtained by softmax for sanity/inference representation. Ranking metrics use only the 19 measured non-WT candidates.

## Frozen candidate grid

- rank `r in {1,2,3,4,5}`
- ridge `lambda in {0, 0.01, 0.1, 1, 10}`
- structural blend `beta in {0, 0.25, 0.5}`
- explicit plain-consensus baseline
- explicit frozen P0 baseline

No grid expansion or changed anchor budget after outer results are read.

## Frozen model selection

Within each outer fold, choose one V22 candidate using leave-one-training-partner-out inner validation over the six outer training partners. Each inner pseudo-held target receives only its six source-selected calibration sites; its remaining 52 sites are evaluation. Selection metric is mean panel Spearman over all inner evaluation panels. Fixed candidate enumeration order breaks exact ties.

## Frozen outer metrics

For each true held-out partner, evaluate only its 52 non-anchor sites. Report panel-macro:

- Spearman
- top-1 best-AA recovery
- top-3 recovery

Arms:

- V22 LLRC
- plain source-partner consensus on exactly the same 52 evaluation sites
- frozen ProteinMPNN P0 on exactly the same 52 evaluation sites

Bootstrap: 20,000 repeats, seed 20261010, resampling the 52 evaluation sites within each of the 8 partners and equal-weighting partners.

## Frozen decision tiers

**Strict upgrade** requires all:

1. V22 bootstrap lower bound > 0.
2. V22-P0 bootstrap lower bound > 0.
3. V22-consensus bootstrap lower bound > 0.
4. V22 beats consensus in per-target macro Spearman for at least 5/8 partners.
5. exactly 6 calibration sites per target and zero calibration/evaluation overlap.
6. normalized-distribution invariants pass.
7. protected final holdout remains sealed.

**Useful survival but not strict upgrade** requires criteria 1, 2, 5, 6 and 7, and V22 macro Spearman no worse than consensus by more than 0.01.

Otherwise V22 fails. No retuning on these outer scores.

## Claim boundary

A strict pass would establish a strong **low-shot partner adaptation** result in this SH3 family. It would not establish cold-start performance, worldwide novelty, or same-benchmark superiority to BA-DDG, StaB-ddG, ProteinGuide or other published systems.