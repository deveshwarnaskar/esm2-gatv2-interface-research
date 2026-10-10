# V37 SACT SH3 independent sequence-diversity stress test — frozen protocol — 2026-10-10

**STATUS: FROZEN BEFORE ANY V37 OUTER SCORE. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
V36 showed that adding partner-sequence distance to sparse experimental calibration significantly improves transfer on the JUN/bZIP network. V37 asks whether the same mechanism survives on the independent MYO3 SH3 system, where the eight interaction partners are far more sequence-diverse and non-homologous.

## Frozen data/access
- Exact V23/V26 MYO3 SH3 functional-score cohort: 58 complete sites, 19 non-WT substitutions per site, eight partner contexts (Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1, Srv2).
- Same four V23/V26 outer folds, with two held-out partners per fold.
- Same training-only highest-variance one-site calibration panel: exactly 19 held-out-partner measurements.
- Same 52 disjoint evaluation sites per held-out partner.
- Same frozen V26 matched simple selector is the primary baseline.
- Partner sequences come from the frozen local UniProt materialization `targets/uniprot.tsv`, SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`.
- Protected original project final holdout remains sealed.

## Frozen sequence prior
For the eight partner proteins, use the full UniProt amino-acid sequence in the frozen TSV. Define pairwise sequence distance as unit-cost Levenshtein edit distance divided by the maximum sequence length. No learned embedding, alignment tuning, domain selection, motif extraction, or post-hoc sequence feature is allowed.

This is deliberately a hard stress test: unlike the homologous 61/62-residue bZIP partner regions in V36, these SH3 partners are diverse full-length proteins. A failure therefore limits the generality of the V36 sequence prior rather than invalidating the JUN result.

## SACT-SH3 predictor
For held-out partner `h`, source sibling `t`, and the frozen 19-mutation calibration panel:
- `d_cal(h,t)` = the exact centered calibration MSE used by V26;
- `d_seq(h,t)` = frozen normalized full-sequence Levenshtein distance.

For candidate `(kappa,beta)`:
`log w_t = -kappa * d_cal(h,t) - beta * d_seq(h,t)`.

Normalize with stable softmax and predict the complete mutation landscape as the weighted average of source sibling landscapes. `beta=0` exactly reduces to the V26 softmax sibling-transfer family.

## Frozen candidate grid and selection
- `kappa in {0.1, 1, 10, 100}` — exact V26 softmax calibration-strength grid.
- `beta in {0, 0.5, 1, 2, 4, 8, 16}`.
- Select one pair independently per outer fold by leave-one-training-partner-out inner validation only.
- No KNN/ridge/LLRC/consensus fallback is allowed inside SACT-SH3.

## Frozen baselines
Reproduce exactly from V26 on the identical access regime:
- V26 `SIMPLE_SELECTOR` (primary comparator);
- V23 budget-1 LLRC;
- zero-target consensus.

## Primary metric
Macro 19-AA panel Spearman across the same 52 unmeasured sites per partner.

Secondary: top-1 and top-3 recovery.

## Frozen strict promotion gate
V37 passes only if all hold:
1. SACT-SH3 positive 95% bootstrap lower bound > 0;
2. SACT-SH3 − V26 SIMPLE_SELECTOR paired bootstrap lower bound > 0;
3. SACT-SH3 beats SIMPLE_SELECTOR on at least 5/8 held-out partners;
4. at least 3/4 outer folds select `beta > 0`;
5. exact V26 SIMPLE_SELECTOR / LLRC / consensus macro reproductions;
6. exact one 19-AA calibration panel and 52 evaluation sites per target, with zero overlap;
7. partner-sequence file hash/integrity checks pass;
8. protected original final holdout remains sealed.

Bootstrap: 20,000 paired held-out-partner resamples, seed `20261010`.

If any criterion fails, preserve the result without changing the sequence representation, distance, candidate grid, folds, calibration site rule, access budget, metric or threshold.

## Claim boundary
A PASS would support the general usefulness of sequence-anchored calibrated sibling transfer beyond homologous bZIP partners. A FAIL would indicate that the V36 sequence prior is context/family dependent. Neither outcome establishes worldwide mathematical novelty.
