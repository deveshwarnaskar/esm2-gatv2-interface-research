# V29 ParE3/ParD3 ACST independent replication — result — 2026-10-10

**FINAL STATUS: `V29_PARDE3_ACST_REPLICATION_PASS` under the frozen strict gate. Novelty claim: NONE. Protected original final holdout remained sealed.**

## Frozen source / cohort
- Source: Ding et al., Nature Ecology & Evolution 2022, DOI `10.1038/s41559-022-01688-0`.
- Public source repository: `ddingding/coevolution_mechanism` at pinned commit `4a03f7a105a2606e812dd8a4fa88272519ddab86`.
- Endpoint: source-authored Bayesian `mean_fit`, defined as mean posterior growth rate relative to the antitoxin single mutant in that sample. This is a growth/interaction-selection phenotype, not Kd, affinity or ddG.
- Exactly 36 high-antitoxin ParD3 mutant-background contexts.
- Exactly 1,931 canonical ParE3 toxin substitutions shared across all 36 contexts, spanning 102 toxin positions. Source `_` stop-state rows were prospectively excluded.
- No duplicate mutation IDs and no non-finite `mean_fit` values in the frozen matrix.
- Each outer fold consumed exactly 19 held-out-background calibration substitutions and scored 1,912 unmeasured substitutions with zero overlap.

## Frozen primary result
| metric | ACST | zero-target consensus |
|---|---:|---:|
| macro Spearman | **0.432863** | 0.404470 |
| centered RMSE | **0.321123** | 0.508783 |
| top-50 overlap | **0.152778** | 0.086667 |

Paired macro Spearman gain: **+0.028393**.

20,000-repeat held-out-background bootstrap, seed 20261010:
- ACST: mean `0.432863`, 95% CI `[0.332077, 0.539294]`.
- CONSENSUS: mean `0.404470`, 95% CI `[0.297364, 0.514336]`.
- ACST − CONSENSUS: mean `+0.028393`, 95% CI **`[+0.007624, +0.045922]`**.

ACST beat consensus on **29/36** held-out backgrounds.

## Expert selection
Training-only nested selection chose `FULL_RIDGE(lambda=100)` in every outer fold. This expert was already present in the frozen V27 ACST expert family; it was not introduced or altered after observing V29 outcomes.

## Frozen gate decision
- ACST lower 95% CI > 0: **PASS**.
- ACST − CONSENSUS lower 95% CI > 0: **PASS**.
- ACST beats consensus on at least 22/36 contexts: **PASS (29/36)**.
- exactly 19 calibration / 1,912 evaluation / zero overlap: **PASS**.
- source commit / 36-context / 1,931-substitution / 102-position invariants: **PASS**.
- protected final holdout sealed: **PASS**.

Therefore V29 is a formal **PASS** with no retuning.

## Interpretation
V29 provides independent-system evidence that a tiny amount of target-context data can be used to adapt a collection of sibling-context mutation landscapes and significantly outperform a zero-target-data sibling consensus. The gain is not restricted to SH3: it appears in the unrelated ParE3/ParD3 toxin-antitoxin system under a much larger 36-context leave-one-background-out evaluation.

The result does **not** establish universal superiority: simple ACST did not achieve a significant paired gain on JUN under V27, and the clean KRAS Table 5 V28 test was directionally positive on 5/6 partners but its paired CI crossed zero. The defensible current statement is that low-shot calibrated sibling transfer shows reproducible benefit in multiple independent systems, with effect size and significance depending on the family/context geometry.

Architectural novelty remains unclaimed until the separate exact-mechanism prior-art audit is complete. The protected original final holdout remains sealed.
