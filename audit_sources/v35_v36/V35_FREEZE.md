# V35 Selective Support Residual (SSR) — frozen JUN protocol — 2026-10-10

**STATUS: FROZEN BEFORE ANY V35 OUTER SCORE. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Motivation
V33 and V34 established a repeatable split: support-conditioned nonlinear models improve partner-specific magnitude / top-hit recovery but degrade global Spearman when their corrections are applied to every mutation. V35 tests a new interface, not a retune of either failed checkpoint: **abstain by default and correct only mutations for which the frozen nonlinear ensemble agrees strongly.**

## Data/access
Reuse the exact frozen V31/V33/V34 JUN development geometry:
- 52 physical bZIP partner contexts;
- 294 complete canonical JUN single-mutant features;
- six deterministic outer folds (`target_index % 6`);
- the same training-only 12 calibration mutations per fold;
- 282 disjoint evaluation mutations per held-out partner;
- original protected project final holdout remains sealed.

This JUN dataset has already served as a development benchmark in prior checkpoints. A V35 PASS is therefore an architecture-development result and requires independent replication before any confirmatory/general claim.

## Frozen components
1. **Backbone:** exact frozen V31 CCRC prediction and fold-specific `(lambda, gamma)` choices. No reselection.
2. **Nonlinear evidence generator:** exact V34 BPSAR architecture, normalization, training loss, optimizer, 400 steps and three deterministic ensemble seeds. No V34 parameter is changed.
3. Baselines: exact CCRC / V31, LLRC / V24, ACST / V25, and zero-target consensus.

## V35 selective correction rule
For held-out target and evaluation mutation `j`, let:
- `b_j` = frozen CCRC backbone score;
- `p_mj` = prediction from V34 BPSAR ensemble member `m in {1,2,3}`;
- `c_mj = p_mj - b_j` = member-specific support-conditioned correction;
- `mu_j = mean_m(c_mj)`;
- `sigma_j = std_m(c_mj, ddof=0)`.

A mutation is **eligible for correction** iff both conditions hold:
1. all three `c_mj` have the same strict sign (all > 0 or all < 0); and
2. `abs(mu_j) >= 2 * sigma_j`.

The V35 score is fixed as:
`SSR_j = b_j + 0.5 * mu_j` for eligible mutations,
and
`SSR_j = b_j` otherwise.

No threshold, shrinkage coefficient, gate, ensemble member, or fallback is selected from outer results. The constants `2` and `0.5` are frozen here. If `sigma_j == 0`, unanimous nonzero corrections are eligible; three exact zero corrections abstain.

## Why this is distinct from V34
V34 always applies the nonlinear residual. V35 uses the same frozen nonlinear evidence only as a **selective uncertainty-gated residual**, leaving the strong linear rank backbone exactly unchanged on low-confidence mutations. It is designed to test whether the partner-specific signal seen in V33/V34 can be used without globally distorting rank.

Selective prediction, ensemble uncertainty and residual gating are established ideas. A PASS would not establish worldwide mathematical novelty; it would establish a stronger architecture under this biological low-shot access regime.

## Primary metric
Macro held-out-partner Spearman over the same 282 unmeasured mutations.

Secondary metrics:
- centered RMSE;
- top-10 overlap;
- fraction of evaluation mutations corrected;
- per-target number of corrected mutations.

## Frozen strict promotion gate
V35 is promoted to independent-family replication only if all hold:
1. SSR positive 95% held-out-partner bootstrap lower bound > 0;
2. SSR − CCRC paired bootstrap lower bound > 0;
3. SSR beats CCRC on at least 31/52 held-out partners;
4. exact CCRC/LLRC/ACST/consensus macro reproductions;
5. SSR centered RMSE is no worse than CCRC by more than `0.01` absolute;
6. SSR top-10 overlap is no worse than CCRC by more than `0.01` absolute;
7. exactly 12 calibration mutations and zero calibration/evaluation overlap;
8. source integrity checks pass;
9. protected original final holdout remains sealed.

Bootstrap: 20,000 paired held-out-partner resamples, seed `20261010`.

If any criterion fails, preserve the result without changing the 2-sigma gate, 0.5 shrinkage, ensemble, loss, fold, access budget, metric or threshold on this checkpoint.
