# V25 JUN matched low-shot baseline challenge — frozen result — 2026-10-10

**FINAL STATUS: LLRC IS NOT JUSTIFIED OVER THE BEST MATCHED SIMPLE BASELINE on the frozen JUN/bZIP 12-measurement access regime.**

**Novelty claim: NONE. Protected original project final holdout: SEALED. V24 remains a valid independent replication against zero-calibration consensus; V25 tests whether LLRC complexity is necessary once simple methods receive the same 12 target measurements.**

## Frozen comparison

All methods received exactly the same 12 held-out-partner mutation measurements and the same sibling-partner training matrix. The same 282 unobserved mutations were evaluated. The simple family was frozen before scoring and contained:

- sibling consensus;
- nearest sibling by centered calibration MSE;
- KNN sibling averages (`k=2,3,5,10`);
- softmax-weighted sibling averages (`tau=0.1,1,10,100`);
- full sibling-residual ridge combinations (`lambda=0.01,0.1,1,10,100`).

A single `SIMPLE_SELECTOR` was chosen independently in each outer fold using leave-one-training-partner-out inner validation only. V24 LLRC was reproduced exactly and used its original frozen rank/ridge selection.

## Result

| Arm | Macro partner Spearman | 95% bootstrap CI |
|---|---:|---:|
| **LLRC** | **0.615936** | [0.554128, 0.677798] |
| **matched SIMPLE_SELECTOR** | **0.615261** | [0.552402, 0.678075] |
| no-target-measurement consensus | 0.612701 | — |

Paired contrasts:

- LLRC - SIMPLE_SELECTOR: mean **`+0.000675`**, 95% CI **`[-0.003302, +0.004895]`** — **not significant**.
- LLRC - consensus: mean `+0.003235`, 95% CI `[+0.000611, +0.005893]` — reproduces V24 and remains significant.

LLRC beat SIMPLE_SELECTOR on only **24/52** held-out partner identities; the frozen superiority requirement was at least 31/52. LLRC still beat zero-calibration consensus on **33/52**, reproducing V24 exactly.

## Simple model selected by inner validation

The matched selector consistently favored strong calibration-weighted sibling transfer rather than nearest-neighbor copying:

- folds 0–4: **SOFTMAX, tau=100**;
- fold 5: **FULL_RIDGE, lambda=100**.

These selections were made before each outer fold was scored.

## Frozen checks

- V24 LLRC macro reproduction: **PASS**
- V24 consensus reproduction: **PASS**
- V24 LLRC-consensus delta reproduction: **PASS**
- V24 33/52 consensus-win reproduction: **PASS**
- LLRC-SIMPLE_SELECTOR bootstrap lower bound > 0: **FAIL**
- LLRC beats SIMPLE_SELECTOR on >=31/52: **FAIL (24/52)**
- exactly 12 calibration mutations per held-out partner: **PASS**
- zero calibration/evaluation overlap: **PASS**
- source integrity: **PASS**
- protected project final holdout sealed: **PASS**

## Interpretation

V24 remains important: using 12 target-specific measurements improves statistically over using no target-specific measurements at all. V25 shows that, on JUN, **the low-rank SVD factorization is not uniquely responsible for that improvement**. A much simpler calibration-weighted transfer across sibling partners performs essentially the same under identical data access.

Therefore the scientifically defensible conclusion is not “LLRC is universally superior.” The broader supported mechanism is:

**shared sibling-partner mutation landscape + a very small target-specific calibration panel + adaptive transfer of sibling evidence to the new partner.**

LLRC is one realization of that principle. On JUN, a high-temperature softmax weighting of sibling partners is sufficient to match it.

## Decision

**Do not promote LLRC complexity as the final architecture yet.** Preserve V22/V23/V24, but challenge the same matched simple baselines on the SH3 regime where LLRC produced the larger gain. If the simple methods also match LLRC there, simplify the primary architecture to calibration-weighted sibling-partner transfer. If LLRC clearly wins there, report the low-rank benefit as family-dependent rather than universal.

Raw result: `results/v25_jun_matched_lowshot_baselines_20261010/result.json`.