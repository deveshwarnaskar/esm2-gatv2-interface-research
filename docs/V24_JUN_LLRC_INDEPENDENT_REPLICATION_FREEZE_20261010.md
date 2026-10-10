# V24 JUN LLRC independent-family replication — frozen protocol — 2026-10-10

**Purpose:** test whether the V22 low-shot latent-residual mechanism transfers from the Myo3 SH3 network to the independent JUN/bZIP interaction network without using the protected project final holdout.

**Base checkpoint:** V22 head `9e65ba7f6403b0e23c2342013c21f7f80d650d8a`.

## Frozen source

Reuse the already-validated JUN loader and pinned source hashes from `run_v19_reference_kernel_jun_confirmation.py`.

The frozen common matrix is expected to contain exactly **294 canonical single-AA JUN substitutions measured across 52 physical bZIP partner contexts**. If those counts or source hashes differ, abort before scoring.

## Frozen outer split

Sort the 52 target names exactly as the validated loader does and use the existing deterministic six folds: target index `j` belongs to fold `j % 6`.

Each outer fold learns only from the remaining partner identities. No mutation rows from held-out partners may enter consensus, residual-basis learning, calibration selection, or hyperparameter selection.

## Frozen V24 mechanism

For outer-training partner matrix `Y_train` over the 294 common mutation features:

1. compute the cross-partner consensus vector `mu`;
2. form residuals `R = Y_train - mu`;
3. compute the SVD residual basis;
4. rank the 294 mutation features by variance across outer-training partners;
5. the top **12 mutation features** form the calibration set for every held-out partner in that fold;
6. the held-out partner supplies only those 12 measured fitness values;
7. infer latent coefficients by ridge regression on those 12 residual observations;
8. reconstruct all 294 mutation effects and score only the remaining **282 mutations**.

The calibration mutations are excluded completely from evaluation.

## Frozen model family / selection

- ranks: {1,2,3,4,5}
- ridge lambda: {0, 0.01, 0.1, 1, 10}
- fallback: plain sibling-partner consensus
- no ProteinMPNN or structural prior in this replication, because V22 selected beta=0 in every SH3 fold and the JUN common matrix is mutation-feature based rather than complete 20-AA site panels.
- choose rank/lambda/fallback separately in each outer fold using leave-one-training-partner-out inner validation only.
- each inner split recomputes consensus, residual basis and the top-12 calibration mutations using only its inner source partners.

## Frozen metrics

Primary: for each held-out partner, Spearman correlation across the 282 unobserved mutation effects; report equal-weight macro over all 52 partners.

Secondary descriptive metrics: centered RMSE and top-10 overlap fraction over the 282 unobserved mutations.

Bootstrap: 20,000 repeats, seed 20261010, resampling the 52 held-out partner identities with replacement. Report V24 and paired V24-minus-consensus.

## Frozen strict replication rule

V24 is an **INDEPENDENT REPLICATION PASS** only if all hold:

1. V24 macro Spearman > 0 and bootstrap lower bound > 0;
2. V24-minus-consensus 95% bootstrap lower bound > 0;
3. V24 beats consensus on at least **31 of 52** held-out partners;
4. exactly 12 target-specific calibration mutations are consumed per held-out partner;
5. calibration/evaluation overlap is zero;
6. source integrity/count checks pass;
7. protected project final holdout remains sealed.

If V24 is positive but fails criteria 2 or 3, record **USEFUL SURVIVAL**, not replication. No post-result retuning is allowed on this branch.

**Novelty claim: NONE.** This is an independent-family validation of a low-shot adaptation mechanism.