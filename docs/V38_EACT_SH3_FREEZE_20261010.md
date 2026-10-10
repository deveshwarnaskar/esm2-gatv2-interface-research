# V38 ESM-2–Anchored Calibrated Transfer (EACT) — frozen SH3 protocol — 2026-10-10

**STATUS: FROZEN BEFORE ANY V38 OUTER SCORE. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Question
V36 showed that partner-sequence information significantly improved low-shot transfer on the homologous JUN/bZIP network, while V37 showed that crude full-sequence Levenshtein distance failed on the sequence-diverse MYO3 SH3 partners. V38 tests whether a frozen protein-language-model representation can supply a more biologically useful partner prior on the exact same prospective SH3 access regime.

## Frozen data/access
- Exact V23/V26/V37 MYO3 SH3 functional-score cohort: eight partner contexts, 58 complete sites, 19 non-WT substitutions/site.
- Exact four V23/V26/V37 outer folds.
- Exact training-only highest-variance one-site calibration panel: 19 held-out-partner measurements.
- Exact 52 disjoint evaluation sites per held-out partner.
- Primary baseline: exact V26 matched `SIMPLE_SELECTOR`; also reproduce V23 LLRC and zero-target consensus.
- Partner sequences: frozen `targets/uniprot.tsv`, SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`.
- Frozen PLM: ESM-2 8M (`esm2_t6_8M_UR50D.pt`), SHA-256 `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928`.
- No held-out mutation outcome is used to build the sequence embedding.
- Protected original project final holdout remains sealed.

## Frozen ESM-2 partner representation
Use final-layer (layer 6) ESM-2 residue representations. Because several partner proteins exceed a single ESM-2 context, split every sequence deterministically into consecutive non-overlapping 900-residue chunks. Mean-pool residue embeddings within each chunk, then take the residue-count-weighted average across chunks. L2-normalize the resulting full-protein embedding.

Partner distance is frozen cosine distance `d_esm(h,t) = 1 - dot(e_h,e_t)` after normalization. No domain selection, motif extraction, fine-tuning, learned projection, or post-hoc embedding manipulation is allowed.

## EACT predictor
For held-out partner `h` and source sibling `t`:
- `d_cal(h,t)` = exact centered 19-mutation calibration MSE used by V26;
- `d_esm(h,t)` = frozen ESM-2 cosine distance.

For candidate `(kappa,beta)`:
`log w_t = -kappa*d_cal(h,t) - beta*d_esm(h,t)`.

Normalize by stable softmax and predict the full held-out landscape as the weighted average of sibling landscapes. `beta=0` exactly recovers the V26 softmax calibration family.

## Frozen candidate grid / model selection
- `kappa in {0.1,1,10,100}`;
- `beta in {0,0.5,1,2,4,8,16}` — unchanged from V36/V37.
- Per outer fold choose one pair using leave-one-training-partner-out inner validation only.
- No KNN, ridge, LLRC, CCRC or consensus fallback is allowed inside EACT.

## Primary metric
Macro held-out-partner 19-AA panel Spearman across the same 52 unmeasured sites. Secondary: top-1 and top-3 recovery.

## Frozen strict promotion gate
V38 passes only if all hold:
1. EACT positive 95% bootstrap lower bound > 0;
2. EACT − V26 SIMPLE_SELECTOR paired bootstrap lower bound > 0;
3. EACT beats SIMPLE_SELECTOR on at least 5/8 partners;
4. at least 3/4 outer folds select `beta > 0`;
5. exact V26 SIMPLE_SELECTOR / LLRC / consensus macro reproductions;
6. exact 19-calibration / 52-evaluation geometry with zero overlap;
7. partner-sequence and ESM-2 checkpoint hashes plus embedding integrity checks pass;
8. protected original final holdout remains sealed.

Bootstrap: 20,000 paired held-out-partner resamples, seed `20261010`.

If any item fails, preserve the result without changing representation, chunking, grid, split, calibration rule, metric or threshold.

## Claim boundary
A PASS would show that a frozen PLM partner representation can rescue sequence-anchored low-shot transfer beyond homologous partners. A FAIL would mean current partner-sequence anchoring is not supported on SH3. ESM-2 embeddings and sequence-conditioned source weighting are established ideas; no worldwide mathematical novelty is claimed.
