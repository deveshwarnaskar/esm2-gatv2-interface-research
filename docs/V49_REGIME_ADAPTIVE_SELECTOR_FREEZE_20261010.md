# V49 Regime-Adaptive Sequence-Calibrated Transfer — frozen protocol — 2026-10-10

**STATUS: FROZEN BEFORE ANY V49 OUTER SCORING. Novelty claim: NONE. The original protected project final holdout remains SEALED.**

## Purpose

V36 established a strict sequence-aware gain on the homologous JUN/bZIP interaction network, while V37 and V38 showed that raw sequence distance and ESM-2 full-partner embeddings do not reliably improve the strong experimental-only transfer baseline on the sequence-diverse SH3 partner set. V39 independently established a training-only Mantel reliability gate that safely rejected an unsupported ESM-2 prior on ParE3/ParD3 and fell back exactly to ACST.

V49 is the preregistered R1 synthesis required by `docs/FINAL_EVIDENCE_AND_STOP_CONDITIONS_20261010.md`. It asks one question only:

> Can the already-frozen V39 training-only reliability principle preserve the experimental-only transfer core when sequence information is uninformative while retaining a sequence-aware gain in the JUN/bZIP regime where sequence information was previously useful?

V49 is a development-side synthesis of already studied systems. It is not an independent-family novelty test and no worldwide novelty claim is permitted from it.

## Frozen systems

### JUN/bZIP
- Exact V24/V25/V31/V36 source geometry: 52 physical bZIP partner contexts and 294 complete canonical JUN single-mutant features.
- Same deterministic six outer folds (`target_index % 6`).
- Same 12 training-only high-variance calibration mutations and 282 disjoint evaluation mutations.
- Exact partner amino-acid sequences from the previously frozen JUN partner table; normalized unit-cost Levenshtein distance divided by maximum sequence length.
- Primary experimental-only comparator: exact V25 ACST/SIMPLE_SELECTOR, expected macro Spearman `0.6152611201673314`.
- Reference sequence-aware checkpoint: V36 SACT macro Spearman `0.6309003078546662`.

### MYO3 SH3
- DMS source and target identities exactly as frozen in V37: Aim21, Arc18, Bbc1, Bzz1, Lsb3, Osh2, Pan1 and Srv2.
- Exact four frozen SH3 outer folds.
- Exact V26 geometry: 58 Myo3 sites x 8 partners x 19 non-WT amino acids.
- Six training-only high-variance anchor sites; only the first anchor site (19 measurements) is exposed for held-out-partner calibration; all six anchors are excluded from evaluation, leaving 52 evaluation sites per held-out partner.
- Exact frozen target sequence table SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`; normalized unit-cost Levenshtein distance divided by maximum sequence length.
- Primary experimental-only comparator: exact V26 SIMPLE_SELECTOR, expected macro panel Spearman `0.7661099865047234`.
- Reference failed sequence-aware checkpoint: V37 SACT-SH3 macro panel Spearman `0.758747`.

The original protected final holdout is not used by either system.

## Frozen training-only regime gate

The gate is the same statistical principle and constants frozen before V39 ParE3/ParD3 scoring.

For each outer fold, using **outer-training contexts only**:

1. Build `D_seq`, the pairwise normalized Levenshtein distance matrix among source partner sequences.
2. Build `D_land`, where `D_land(i,j) = 1 - Spearman(y_i, y_j)` using the complete source mutation landscapes only.
3. Compute Spearman correlation `rho` between the upper triangles of `D_seq` and `D_land`.
4. Run a one-sided Mantel permutation test by jointly permuting source-context labels in `D_seq`.
5. Use exactly `5,000` permutations and `alpha = 0.05`.
6. The fold is sequence-eligible iff `rho > 0` and the one-sided permutation p-value is `< 0.05`.
7. Deterministic permutation seed is `20261010 + outer_fold_index`.

The held-out target's unmeasured mutation outcomes are never used in this gate. The held-out target's calibration outcomes are also not used to decide whether the sequence channel is globally eligible.

No family-name heuristic, hand-coded homologous/non-homologous label, outer score, or final-holdout information is allowed in the regime decision.

## Frozen predictor policy

### If the training-only gate is ineligible
Use the exact matched experimental-only ACST/SIMPLE_SELECTOR family and training-only inner selection already frozen for the system:
- JUN: exact V25 `SIMPLE_CANDIDATES` and leave-one-training-partner-out selection.
- SH3: exact V26 `SIMPLE_CANDIDATES` and leave-one-training-partner-out selection.

This path must reproduce the corresponding frozen ACST/SIMPLE_SELECTOR prediction exactly.

### If the training-only gate is eligible
Perform training-only inner model selection over the union of:
1. the exact system-specific ACST/SIMPLE_SELECTOR candidate family; and
2. the exact V36/V37 SACT candidate grid:
   - `tau in {0.1, 1, 10, 100}`
   - `beta in {0, 0.5, 1, 2, 4, 8, 16}`.

SACT source weights are unchanged:

`log w_s = -d_cal(target,s)/tau - beta*d_seq(target,s)`

with numerically stable softmax normalization.

For JUN, `d_cal` is the exact V25 centered MSE on the 12 calibration mutations. For SH3, `d_cal` is the exact V26 centered 19-AA calibration-panel MSE.

All inner scores use leave-one-training-context-out pseudo-targets and the same system-specific primary Spearman metric. Deterministic candidate order breaks exact ties; ACST candidates are ordered before SACT candidates, making the selector conservative when inner scores are identical.

## Frozen output name

The candidate is **V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)**.

## Frozen metrics and uncertainty

### JUN
- Primary: macro held-out-partner Spearman over the 282 unmeasured mutations.
- Secondary: centered RMSE and top-10 overlap using the frozen V36 metrics.
- Bootstrap: exact existing JUN held-out-partner bootstrap implementation, 20,000 repeats, seed `20261010`.

### SH3
- Primary: macro panel Spearman across the 8 x 52 held-out evaluation panels.
- Secondary: top-1 and top-3 recovery.
- Bootstrap: exact V22/V23/V26 stratified bootstrap, 20,000 repeats, seed `20261010`.

## Frozen R1 promotion gate

V49 is a strict R1 **PASS** only if every item below passes.

### Integrity
1. Exact V25 JUN ACST, V36 JUN SACT, V26 SH3 SIMPLE_SELECTOR, and V37 SH3 SACT reference metrics reproduce to numerical tolerance where directly recomputed.
2. Frozen calibration budgets and evaluation geometry are unchanged with zero calibration/evaluation overlap.
3. All source/sequence integrity checks pass.
4. The original protected final holdout remains sealed.

### JUN retention
5. Sequence gate is eligible in at least **4 of 6** JUN outer folds.
6. A sequence-aware SACT expert with `beta > 0` is selected in at least **4 of 6** JUN outer folds.
7. `RA-SACT - ACST` paired bootstrap 95% CI has lower bound `> 0`.
8. RA-SACT beats ACST on at least **31 of 52** JUN held-out partner identities.

### SH3 protection
9. The sequence gate is ineligible in **all 4 of 4** SH3 outer folds.
10. Consequently, V49 SH3 predictions reproduce exact V26 SIMPLE_SELECTOR predictions and macro panel Spearman `0.7661099865047234` to tolerance `1e-12`.

If any criterion fails, V49 is an R1 **FAIL**. Per the V47 stop condition, a failure does **not** trigger another open-ended architecture search. The supported final development family then becomes experimental low-shot calibrated transfer as the general core, with V36 sequence anchoring retained only as a separately justified regime-specific option.

## Claim boundary

A V49 PASS would establish a useful **regime-adaptive policy** over already established components. It would not establish new attention mathematics, new collaborative-filtering mathematics, or worldwide method novelty. The potentially distinctive scientific claim remains the narrow low-shot unseen interaction/context landscape-completion formulation, subject to the final prior-art review and confirmation protocol.

No V49 outer result may be used to alter this gate, thresholds, candidate grids, calibration budgets, folds, distance metric, statistical test, tie-breaking policy, metrics, or pass/fail language.