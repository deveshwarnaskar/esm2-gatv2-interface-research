# V42 RACT — Regime-Adaptive Calibrated Transfer — FROZEN R1 PROTOCOL — 2026-10-10

**Target repository branch:** `research/v42-regime-adaptive-dual-head-transfer-20261010`  
**Scientific name used by this protocol:** **RACT — Regime-Adaptive Calibrated Transfer**  
**Status:** FROZEN LOCALLY BEFORE ANY V42 R1 OUTER RESCORING.  
**Novelty claim:** NONE.  
**Original protected final holdout:** MUST REMAIN SEALED.

The earlier mutation-level dual-head/router idea attached to the branch name is abandoned before V42 scoring because the independent V35/V36 audit showed that selective support/reranking had already failed. V42 instead addresses the explicit R1 stop-condition question in `FINAL_EVIDENCE_AND_STOP_CONDITIONS_20261010.md`.

## R1 question

Can one training-only rule:

1. preserve the robust experimental-only calibrated-transfer behavior when sequence similarity is not informative; and
2. retain the strict V36 JUN/bZIP gain when sequence similarity is informative?

V42 is a development synthesis over already-used families. It is NOT an independent validation. V44/EnvZ is the independent stress-test lane.

## General RACT operator

For every outer fold:

### Step 1 — freeze the exact family access regime

Reuse each historical frozen calibration/evaluation geometry exactly:
- JUN/bZIP: V36 geometry, 12 target calibration mutations, 282 evaluation mutations, 52 contexts, same 6 folds.
- MYO3 SH3: V26/V37 geometry, one complete 19-AA calibration site panel and the same 52 evaluation sites, 8 contexts, same 4 folds.
- ParE3/ParD3: V29/V39 geometry, 19 target calibration substitutions and 1,912 evaluation substitutions, 36 contexts, leave-one-context-out.

No target-label budget, anchor rule, fold, or evaluation set may change.

### Step 2 — training-only sequence-reliability gate

Using OUTER-TRAINING CONTEXTS ONLY:

1. Build pairwise normalized Levenshtein sequence distances:
   `D_seq(i,j) = Lev(seq_i, seq_j) / max(len(seq_i), len(seq_j))`.

2. Build pairwise full source-landscape distances:
   `D_land(i,j) = 1 - Spearman(Y_i, Y_j)`.

3. Compute a one-sided Mantel test between the upper triangles of `D_seq` and `D_land`.

Frozen test:
- statistic: Spearman correlation;
- permutations: 5,000;
- seed: `20261010 + outer_fold_index`;
- sequence prior is **eligible** iff:
  - observed Mantel rho > 0, AND
  - one-sided permutation p < 0.05.

This gate never reads the held target's evaluation outcomes.

### Step 3 — exact experimental-only fallback

If sequence prior is NOT eligible:
- select and run the exact historical experimental-only ACST/simple-transfer candidate family for that family using its original training-only selection protocol.
- No sequence term enters prediction.
- The outer prediction must reproduce the corresponding experimental-only baseline if all integrity checks match.

Historical core comparators:
- JUN: exact V25/V27 ACST.
- SH3: exact V26 SIMPLE_SELECTOR / ACST family.
- ParE3/ParD3: exact V29 ACST.

### Step 4 — eligible sequence-aware union

If sequence prior IS eligible, training-only model selection may choose from the union of:

A. the exact historical ACST/simple-transfer experts for that family; and

B. V36-style SACT softmax experts:
- `tau ∈ {0.1, 1, 10, 100}`
- `beta ∈ {0.5, 1, 2, 4, 8, 16}`

For a SACT candidate:
- `cal_mse_s = mean((source_s[cal] - pseudo_target[cal])^2)`
- `w_s ∝ exp(-cal_mse_s / tau - beta * D_seq(target,s))`
- prediction = weighted sum of complete source landscapes.

Candidate selection uses leave-one-TRAINING-context-out pseudo-target validation only.
- For each pseudo-target, recompute the calibration set using only the remaining inner sources under the family's frozen historical anchor rule.
- Score on the pseudo-target's disjoint inner evaluation set.
- Candidate criterion: mean inner Spearman.
- Deterministic ties: historical ACST experts first in their existing order, then SACT ordered by `(tau,beta)` in the grid order above.

No held outer evaluation label may enter gate or candidate selection.

## Frozen context sequence definitions

Use the exact sequence representation already source-identified for each family, with no post-score edits:

### JUN/bZIP
Use the exact partner-sequence strings loaded by V36 from its frozen partner table. Do not replace them with full-length proteins or PLM embeddings.

### MYO3 SH3
Use the exact target partner sequences frozen in V37 `targets/uniprot.tsv`. Do not add domain annotations or PLM embeddings.

### ParE3/ParD3
Use the exact 93-aa ParD3 background sequences constructed by V39 from the frozen WT sequence plus each background mutation label. Use raw normalized Levenshtein; do not substitute the V39 ESM-2 distance.

The representation differs only because each public dataset exposes a different context sequence object. The distance operator is identical across all three families.

## Primary evaluation

Primary metric in every family: the same frozen Spearman rank metric used by the corresponding historical checkpoint.

Secondary metrics: reproduce the same frozen family-specific magnitude/top-k metrics already reported. They do not control R1 promotion.

All historical comparator reproductions must match their committed values within the existing repository tolerance.

## Family-level R1 requirements

### JUN/bZIP preservation requirement

RACT must:
1. have positive macro Spearman;
2. beat exact JUN ACST with paired 95% bootstrap lower bound > 0;
3. beat ACST on at least 31/52 held-out partner contexts;
4. activate/select a sequence-aware SACT expert in at least 4/6 outer folds;
5. retain the V36 gain: `RACT macro Spearman >= 0.628900`
   (V36 SACT `0.630900` minus a preregistered absolute tolerance of `0.002`).

The tolerance is frozen before V42 rescoring and may not be altered.

### SH3 non-damage requirement

RACT must:
1. have positive macro Spearman;
2. not reduce the exact V26 SIMPLE_SELECTOR macro rank score:
   `RACT macro Spearman >= 0.766110 - 1e-6`;
3. have paired `RACT - V26` bootstrap 95% lower bound >= `-0.005`;
4. preserve the one-panel access regime and exact baseline reproduction.

This is intentionally a non-inferiority/no-damage gate, not a requirement that sequence information improve SH3.

### ParE3/ParD3 non-damage requirement

RACT must:
1. have positive macro Spearman;
2. not reduce exact V29 ACST macro rank score:
   `RACT macro Spearman >= 0.432863 - 1e-6`;
3. have paired `RACT - V29 ACST` bootstrap 95% lower bound >= `-0.005`;
4. preserve exact 19-calibration / 1,912-evaluation geometry;
5. preserve exact baseline reproduction.

## Overall R1 decision

`V42_RACT_R1_PASS` only if ALL JUN, SH3 and ParE3/ParD3 requirements pass.

If V42 passes:
- freeze RACT as the final development policy;
- stop architecture search;
- finish V44 independent EnvZ stress testing;
- only then finalize the protected-holdout preregistration.

If V42 fails:
- DO NOT create another arbitrary successor;
- freeze the final supported method family as:
  **experimental low-shot calibrated transfer as the general core, with sequence anchoring only as a separately justified regime-specific option**;
- V36 remains the positive JUN specialization;
- V37/V38/V39 remain the limitation evidence.

## Bootstrap

Use the exact historical bootstrap for each family when comparing against its historical baseline:
- JUN: 20,000 paired held-out-partner bootstrap, seed 20261010.
- SH3: 20,000 paired held-out-partner bootstrap, seed 20261010.
- ParE3/ParD3: 20,000 paired held-out-context bootstrap, seed 20261010.

No new bootstrap unit may be introduced for R1.

## Integrity / leakage checks

Required:
- gate uses outer-training contexts only;
- model selection uses outer-training contexts only;
- inner pseudo-target calibration anchors are recomputed without pseudo-target outcomes except the allowed calibration labels;
- outer calibration/evaluation overlap = zero;
- exact historical data hashes/provenance reproduce;
- exact historical baselines reproduce;
- protected final holdout sealed;
- all negative checkpoints preserved.

## Claim boundary

Even a V42 PASS does not create a new mathematical primitive. Mantel gating, sequence distances, softmax source weighting and nested model selection are established methods.

A PASS would support a practical architecture/policy claim:

> low-shot calibrated transfer with an auxiliary sequence channel that is admitted only when source-context evidence prospectively supports sequence-to-landscape correspondence.

Worldwide novelty remains unclaimed pending manuscript-stage exact-mechanism review.
