# V39 Sequence-Prior Ridge Transfer (SPRT) — frozen JUN protocol — 2026-10-10

**STATUS: FROZEN BEFORE ANY V39 OUTER SCORE. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
V36 showed a strict JUN gain from adding partner-sequence similarity to calibration-weighted sibling transfer. V37/V38 showed that simple sequence anchoring is not universally superior on SH3. V39 tests a stronger integration: use sequence similarity as a **prior over sibling residual weights inside the ridge calibration problem**, so experimental measurements can override the prior when sequence is misleading.

## Frozen data/access
Reuse the exact V24/V25/V31/V36 JUN development geometry:
- 52 physical bZIP partner contexts;
- 294 complete canonical JUN single-mutant features;
- six deterministic outer folds (`target_index % 6`);
- same training-only 12 calibration mutations per fold;
- 282 disjoint evaluation mutations per held-out partner;
- same frozen partner-table sequences and source-integrity checks;
- protected original project final holdout remains sealed.

This is a development experiment on a previously used family. A PASS requires later independent replication.

## Frozen sequence prior
Use the exact normalized Levenshtein partner-sequence distance from V36 on the frozen 61/62-residue quantified bZIP partner sequences.

For held-out partner `h`, source partners `t`, source mean landscape `mu`, and source residual matrix `R_t = Y_t - mu`:
- sequence-prior weights: `w0_t = softmax(-beta * d_seq(h,t))`;
- calibration design matrix: `X = R[:, anchors]^T`;
- target calibration residual: `z = Y_h[anchors] - mu[anchors]`.

## SPRT estimator
For candidate `(lambda,beta)`, solve

`w* = argmin_w ||Xw-z||^2 + lambda ||w-w0||^2`

with closed form

`w* = (X^T X + lambda I)^(-1) (X^T z + lambda w0)`.

Predict the held-out landscape as `mu + w* R`.

Because source residuals are centered across sibling partners, uniform `w0` lies in the null prediction direction. Therefore `beta=0` recovers the zero-centered FULL_RIDGE prediction at the same `lambda`; SPRT nests that V25 baseline family.

## Frozen candidate grid and selection
- `lambda in {0.01, 0.1, 1, 10, 100}` — exact V25 ridge grid;
- `beta in {0, 0.5, 1, 2, 4, 8, 16}` — unchanged V36/V37/V38 sequence-strength grid.

Choose one pair independently per outer fold by leave-one-training-partner-out inner validation only, maximizing macro Spearman over the same training-derived evaluation mutations. No outer score influences selection.

## Frozen primary comparator and baselines
Primary comparator: exact V36 SACT under the same 12-measurement budget.
Also reproduce exact V25 ACST, V31 CCRC, and zero-target consensus.

## Frozen promotion gate
Promote V39 only if every criterion holds:
1. SPRT positive 95% bootstrap lower bound > 0;
2. SPRT − V36 SACT paired bootstrap lower bound > 0;
3. SPRT beats SACT on at least 31/52 held-out partners;
4. at least 4/6 folds select `beta > 0`;
5. exact SACT/ACST/CCRC/consensus macro reproductions;
6. SPRT centered RMSE is no worse than SACT by more than `0.01` absolute;
7. SPRT top-10 overlap is no worse than SACT by more than `0.01` absolute;
8. exact 12-calibration / 282-evaluation / zero-overlap and source-integrity checks;
9. protected original final holdout remains sealed.

Bootstrap: 20,000 paired held-out-partner resamples, seed `20261010`.

If any criterion fails, preserve it without changing the prior, grid, folds, calibration rule, access budget, metric or thresholds.

## Claim boundary
Prior-centered ridge regression and sequence-conditioned transfer are established mathematical ideas. A PASS would establish a stronger architecture in this low-shot interaction-context setting, not worldwide mathematical novelty.
