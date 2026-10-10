# V36 Sequence-Anchored Calibrated Transfer (SACT) — frozen JUN protocol — 2026-10-10

**STATUS: FROZEN BEFORE OUTER SCORING. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
Does adding an independent partner-sequence prior to the sparse target calibration signal improve transfer beyond V25 ACST on the exact same JUN/bZIP 12-measurement access regime?

## Frozen data/access
- Exact V24/V25/V31 JUN workbook and partner-table SHA-256 integrity checks.
- 52 physical bZIP partner contexts; exact partner amino-acid sequences come from the frozen partner table.
- 294 complete canonical JUN single-amino-acid mutation features.
- Same deterministic six outer folds (`target_index % 6`).
- Same training-only top-variance 12 calibration mutations as V24/V25/V31.
- Exactly 12 held-out-partner mutation measurements; 282 disjoint evaluation mutations.
- Partner sequence is available metadata for the new partner and uses no mutation outcome.
- Protected original final holdout remains sealed.

## Frozen partner-sequence distance
For every pair of partner-context amino-acid sequences, compute unit-cost Levenshtein edit distance and divide by the maximum sequence length. The 52 quantified partner sequences are 61 or 62 residues long, yielding a deterministic normalized bZIP-region sequence distance without a learned embedding or model download.

For a held-out target partner `h` and sibling source partner `t`:
- `d_cal(h,t)` = mean squared error between their measured values on the 12 calibration mutations;
- `d_seq(h,t)` = normalized Levenshtein distance between their partner sequences.

## SACT predictor
For candidate `(tau, beta)`:

`log w_t = -d_cal(h,t) / tau - beta * d_seq(h,t)`

Normalize weights with a numerically stable softmax and predict every mutation as the weighted average of the complete sibling-partner mutation landscapes.

This adds partner identity information to calibration-weighted transfer. It does not use the held-out partner's unmeasured mutation outcomes.

## Frozen candidate grid
- calibration temperature `tau in {0.1, 1, 10, 100}` — exactly the V25 softmax temperature grid;
- sequence weight `beta in {0, 0.5, 1, 2, 4, 8, 16}`.

`beta=0` exactly reduces to the V25 softmax-weighted sibling-transfer family. No KNN, ridge, LLRC, CCRC or consensus fallback is allowed inside the SACT selector.

The `(tau,beta)` pair is chosen independently within each outer fold using leave-one-training-partner-out inner validation only. Inner pseudo-target sequence distances and calibration values are computed only from the inner training partners plus that pseudo-target's 12 measured calibration mutations.

## Frozen matched baselines
Reproduce on the identical 12-calibration / 282-evaluation regime:
- V25 ACST / SIMPLE_SELECTOR: macro Spearman `0.6152611201673314`;
- V24 LLRC: `0.6159364592971084`;
- V31 CCRC: `0.6162063530994293`;
- zero-target consensus: `0.6127009801504468`.

## Primary metric
Macro held-out-partner Spearman over the 282 unmeasured mutations.

## Frozen strict promotion gate
SACT is promoted only if every criterion passes:
1. SACT bootstrap lower 95% bound > 0.
2. SACT − ACST paired bootstrap lower 95% bound > 0.
3. SACT beats ACST on at least 31/52 held-out partners.
4. At least 4/6 outer folds select `beta > 0`.
5. Exact ACST/LLRC/CCRC/consensus macro reproductions.
6. Exactly 12 calibration mutations, zero calibration/evaluation overlap and source integrity checks pass.
7. Protected original final holdout remains sealed.

Secondary descriptive comparisons to LLRC and CCRC are recorded but are not required for the primary SACT-vs-ACST mechanism gate.

If any criterion fails, preserve V36 without retuning the sequence distance, tau/beta grid, calibration rule, split, metric or threshold.

## Interpretation boundary
Sequence-kernel/source-weighting methods are established ideas. A PASS would show that partner-sequence identity contains transferable information beyond sparse experimental calibration in this interaction-context landscape; it would not by itself prove worldwide mathematical novelty.
