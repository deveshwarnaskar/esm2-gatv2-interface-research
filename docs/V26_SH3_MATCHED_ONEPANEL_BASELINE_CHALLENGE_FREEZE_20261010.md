# V26 SH3 matched one-panel baseline challenge — frozen protocol — 2026-10-10

**Purpose:** determine whether the V23 one-panel LLRC advantage on Myo3 SH3 requires the low-rank residual factorization once simpler methods receive the exact same one complete 19-AA calibration panel.

**Base checkpoint:** V23 documented head `e8ac482f74e8d683f8d5a106638725cf9440d172`.

**No V26 outer score has been read before this freeze. Novelty claim: NONE. Protected project final holdout remains sealed.**

## Frozen data / outer split

Reuse the V23 complete-58 Myo3 SH3 cohort and exact eight physical partner contexts. Reuse the same four held-out-target folds.

For each outer fold:

- rank all 58 sites by mean cross-partner mutation variance using only the six outer-training partners;
- retain the same top-six ordered anchor set used by V23;
- the held-out partner supplies only the **first anchor site's 19 non-WT mutation measurements**;
- all six anchor sites are excluded from scoring, exactly as in V23, leaving the same **52 evaluation sites** for every held-out partner;
- all methods see the same six sibling-partner landscapes and exactly the same 19 held-out-partner calibration values.

## Frozen LLRC reproduction arm

Reproduce V23 budget-1 LLRC using the same shared consensus + residual SVD + ridge latent calibration mechanism. Since every frozen V23 budget-1 outer choice had ProteinMPNN blend `beta=0`, V26 evaluates the exact relevant beta-zero LLRC family only:

- ranks {1,2,3,4,5};
- ridge lambda {0,0.01,0.1,1,10};
- consensus fallback;
- leave-one-training-partner-out inner selection;
- every inner split recomputes its own top-six ordered anchors from inner-source partners and uses only the first anchor panel for calibration while scoring the other 52 sites.

V26 is invalid unless this arm exactly reproduces frozen V23 budget-1 macro panel Spearman `0.765987685560054`, consensus `0.7576501349527665`, paired LLRC-consensus mean delta `0.008337550607287443`, and 6/8 partner-level wins, within numerical tolerance.

## Frozen matched simple family

For each outer fold select exactly one `SIMPLE_SELECTOR` by leave-one-training-partner-out inner validation among:

1. **CONSENSUS** — sibling-partner mean, ignores held-out calibration values.
2. **NEAREST** — choose the sibling partner with minimum centered MSE across the 19 calibration substitutions and copy its full mutation landscape.
3. **KNN-k** — average the `k` siblings with smallest centered calibration MSE, `k in {2,3,5}`.
4. **SOFTMAX-tau** — weight all siblings by `softmax(-tau * centered_calibration_MSE)`, `tau in {0.1,1,10,100}`.
5. **FULL-RIDGE-lambda** — fit a ridge-regularized linear combination of complete sibling residual landscapes using only the 19 calibration residuals, `lambda in {0.01,0.1,1,10,100}`; reconstruct consensus + weighted sibling residuals.

Every inner split recomputes anchor order from inner-source partners only. Outer held-out results cannot affect selector choice.

## Metrics / bootstrap

Primary panel metric: Spearman over the 19 non-WT candidates at each of the same 52 evaluation sites. Report macro over all 8 partners × 52 sites and per-partner macro Spearman.

Secondary: Top-1 and Top-3 best-AA recovery.

Bootstrap: same frozen V23 procedure, 20,000 repeats seed `20261010`, resampling the 52 evaluated sites within each of the eight partner identities and averaging partners equally. Report LLRC, SIMPLE_SELECTOR, LLRC-SIMPLE_SELECTOR and LLRC-CONSENSUS.

## Frozen decision

LLRC is **MATCHED-BASELINE SUPERIOR ON SH3** only if all hold:

1. exact V23 budget-1 reproduction invariants pass;
2. LLRC-SIMPLE_SELECTOR bootstrap 95% lower bound > 0;
3. LLRC beats SIMPLE_SELECTOR on at least 5/8 partner identities;
4. LLRC positive bootstrap lower bound > 0;
5. exactly one complete 19-AA calibration panel is consumed per held-out partner;
6. calibration/evaluation overlap is zero;
7. protected final holdout remains sealed.

If criteria 2 or 3 fail, the low-rank factorization is not justified over the matched simple baseline on SH3 either. In that case the preferred final mechanism becomes the simplest calibration-weighted sibling-transfer method supported across both SH3 and JUN.

No post-result edits to baseline family, hyperparameters, anchors, folds, metrics or thresholds are permitted on this branch.