# V38 ESM2-Anchored Calibrated Transfer (EACT) on ParE3/ParD3 — frozen protocol — 2026-10-10

**STATUS: FROZEN BEFORE ANY V38 OUTER SCORE IS READ. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Purpose
Test whether V36 sequence anchoring generalizes to an independent toxin-antitoxin system when raw edit distance is nearly degenerate. The 36 ParD3 contexts are single-mutant backgrounds, so V38 uses a frozen ESM-2 representation-derived context distance rather than Levenshtein distance.

## Frozen provenance
- Base checkpoint: V29 ParE3/ParD3 ACST at `05df6faa243352b5166bb1ebe62b3a30ae9a5009`.
- Source: `ddingding/coevolution_mechanism`, commit `4a03f7a105a2606e812dd8a4fa88272519ddab86`.
- Same V29 cohort/access: 36 backgrounds, 1,931 shared substitutions, 19 calibration and 1,912 evaluation values per held-out background.
- ESM model: `esm2_t6_8M_UR50D`, representation layer `6`; checkpoint SHA256 `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928`.
- WT ParD3 length `93`, sequence SHA256 `4956f0edf104dead9777f85ecc4b3c5ed53f7b0d25edb79c6c4cceca251b9238`.

## Frozen sequence descriptor
For each single-mutant ParD3 background, subtract WT ESM-2 representations at (a) the mutated residue and (b) the full-sequence mean. L2-normalize local and global displacement vectors separately, concatenate them, and L2-normalize again. Context distance is `1 - cosine(descriptor_target, descriptor_source)`. No V38 fitness outcomes enter the descriptor.

## Frozen candidate family
All standard V29 ACST experts remain unchanged and appear first in deterministic tie-breaking. Added candidates:
- `ESM_RIDGE(lambda,beta)`: centered FULL_RIDGE with source penalty `lambda * exp(beta*d_ESM)`, lambda in {10,100,1000}, beta in {0.25,0.5,1,2,4}.
- `ESM_SOFTMAX(tau,beta)`: centered calibration-error softmax with extra `-beta*d_ESM`, tau in {0.1,1,10,100}, beta in {0.25,0.5,1,2,4}.

## Frozen selection/evaluation
Leave one of 36 backgrounds out. Select expert/hyperparameters by inner leave-one-background-out on the other 35 only. Use V29 training-only top-variance calibration selection. The held target supplies exactly 19 calibration outcomes; score the disjoint remaining 1,912. Compare directly against exact reproduced V29 ACST.

## Frozen strict PASS criteria
All must hold: EACT positive bootstrap lower bound >0; paired EACT-ACST lower bound >0; EACT wins at least 22/36 backgrounds; beta>0 ESM expert selected at least 18/36; exact V29 ACST per-background reproduction; 19/1912 access and zero overlap; source/model integrity; protected holdout sealed.

No grid, descriptor, split, calibration rule, metric, or threshold may be retuned after scoring.
