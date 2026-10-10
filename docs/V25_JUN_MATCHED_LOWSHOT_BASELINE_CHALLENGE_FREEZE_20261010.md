# V25 JUN matched low-shot baseline challenge — frozen protocol — 2026-10-10

**Purpose:** determine whether the V24 LLRC mechanism is actually needed once simpler methods receive the exact same 12 target-specific JUN calibration measurements.

**Base checkpoint:** V24 independent replication result/doc head `fe901966cbfe85f657ac013befb6d3f6d6bf3c88`.

**No V25 outer score has been read before this freeze. Novelty claim: NONE. Protected project final holdout remains sealed.**

## Frozen data and split

Reuse V24 without alteration:

- exact pinned Bendel et al. JUN Supplementary Data 3 and partner-table SHA-256 hashes;
- exactly 52 sorted physical bZIP partner contexts;
- exactly 294 canonical JUN substitutions complete across all 52 partners;
- deterministic six outer folds: sorted target index `j` belongs to fold `j % 6`;
- in each outer fold, choose the top 12 calibration mutations by mutation variance using only outer-training partners;
- evaluate only the remaining 282 mutations for each held-out partner;
- calibration/evaluation overlap must be zero.

Every V25 method receives **exactly the same 12 held-out-partner measurements** and the same sibling-partner training matrix.

## Frozen LLRC arm

Reproduce the V24 procedure exactly:

- sibling-partner consensus `mu`;
- residual matrix `R = Y_train - mu`;
- SVD residual basis;
- ranks {1,2,3,4,5};
- ridge lambda {0,0.01,0.1,1,10};
- consensus fallback;
- hyperparameter/model selection by leave-one-training-partner-out inner validation only, recomputing anchors and residual basis within each inner split.

V25 must reproduce the frozen V24 LLRC macro Spearman `0.6159364592971084`, consensus `0.6127009801504468`, V24-consensus bootstrap mean `0.0032354791466615595`, and 33/52 LLRC-over-consensus wins. Failure invalidates the challenge.

## Frozen matched simple-baseline family

For every outer fold, independently select one competing baseline by leave-one-training-partner-out inner validation among the following. Every inner split recomputes its top-12 calibration mutations from inner-source partners only.

1. **CONSENSUS** — sibling-partner mean, ignores calibration values.
2. **NEAREST** — choose the single sibling partner whose 12 calibration values have the smallest centered MSE to the held-out calibration values; copy that sibling's full mutation profile.
3. **KNN-k** — choose the `k` siblings with smallest centered calibration MSE and average their full profiles, `k in {2,3,5,10}`.
4. **SOFTMAX-tau** — weight all sibling profiles by `softmax(-tau * centered_calibration_MSE)`, `tau in {0.1,1,10,100}`.
5. **FULL-RIDGE-lambda** — learn a ridge-regularized linear combination of the complete sibling residual profiles from the 12 target calibration residuals, with `lambda in {0.01,0.1,1,10,100}`; reconstruct `mu + w^T R`.

`SIMPLE_SELECTOR` is the single baseline/hyperparameter combination with the highest inner macro Spearman in that outer fold, using deterministic family order above for exact ties. Outer held-out results cannot affect this selection.

## Metrics

Primary: per-held-partner Spearman over the same 282 unobserved mutations, then equal-weight macro over all 52 partners.

Secondary: centered RMSE and top-10 overlap.

Bootstrap: 20,000 partner-level paired resamples, seed `20261010`, for:

- LLRC;
- SIMPLE_SELECTOR;
- LLRC - SIMPLE_SELECTOR;
- LLRC - CONSENSUS.

## Frozen decision rule

LLRC is **MATCHED-BASELINE SUPERIOR** only if all of the following hold:

1. V24 reproduction invariants pass exactly within numerical tolerance;
2. LLRC-SIMPLE_SELECTOR 95% bootstrap lower bound > 0;
3. LLRC beats SIMPLE_SELECTOR on at least 31/52 held-out partners;
4. LLRC macro Spearman is positive with bootstrap lower bound > 0;
5. source integrity/count checks pass;
6. exactly 12 calibration mutations are consumed per held-out partner for all calibration-using methods;
7. zero calibration/evaluation overlap;
8. protected final holdout remains sealed.

If criteria 2 or 3 fail, LLRC is **NOT JUSTIFIED OVER THE MATCHED SIMPLE BASELINE**, even if LLRC remains predictive. In that case the simpler selected baseline becomes the preferred mechanism under this access regime.

No post-result additions/removals of baselines, hyperparameters, folds, anchors, thresholds, or metrics are permitted on this branch.