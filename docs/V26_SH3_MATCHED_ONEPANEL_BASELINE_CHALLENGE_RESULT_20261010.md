# V26 SH3 matched one-panel baseline challenge — frozen result — 2026-10-10

**FINAL STATUS: LLRC IS NOT JUSTIFIED OVER THE BEST MATCHED SIMPLE BASELINE on the frozen SH3 one-panel access regime.**

**Novelty claim: NONE. Protected original project final holdout: SEALED. V23 remains a valid one-panel improvement over zero-target-data consensus; V26 asks whether its SVD/low-rank machinery is necessary.**

## Frozen comparison

Every method received exactly one complete held-out-partner calibration site = **19 non-WT measurements**, the same six sibling-partner landscapes, the same training-only ordered anchor set, and the exact same 52 evaluation sites used in V23.

The matched simple family contained consensus, nearest sibling, KNN sibling averages, softmax calibration-weighted sibling averages, and full-ridge sibling-residual combinations. One simple model/hyperparameter was selected per outer fold using training partners only.

The V23 budget-1 LLRC arm was reproduced exactly before the matched comparison was accepted.

## Result

| Arm | Macro panel Spearman | 95% bootstrap CI |
|---|---:|---:|
| **matched SIMPLE_SELECTOR** | **0.766110** | [0.749549, 0.782283] |
| LLRC / frozen V23 budget-1 | 0.765988 | [0.750325, 0.781427] |
| zero-target-measurement consensus | 0.757650 | — |

Paired contrasts:

- LLRC - SIMPLE_SELECTOR: mean **`-0.000122`**, 95% CI **`[-0.006022,+0.006153]`** — no evidence LLRC is better.
- LLRC - consensus: mean `+0.008338`, 95% CI `[+0.003386,+0.013377]` — exact V23 reproduction and still significant.

LLRC beat SIMPLE_SELECTOR on only **3/8** partner identities; the frozen superiority threshold was 5/8. LLRC still beat zero-calibration consensus on 6/8, reproducing V23.

## Training-only simple selections

- fold 0: **FULL_RIDGE, lambda=1**
- fold 1: **SOFTMAX, tau=10**
- fold 2: **FULL_RIDGE, lambda=10**
- fold 3: **SOFTMAX, tau=100**

This is useful mechanistically: neither one fixed nearest-neighbor rule nor one universal weighting temperature dominates. What transfers is an adaptive calibration-weighted combination of sibling landscapes.

## Frozen checks

- exact V23 budget-1 LLRC macro reproduction: **PASS**
- exact V23 consensus reproduction: **PASS**
- exact V23 LLRC-consensus paired delta reproduction: **PASS**
- exact V23 6/8 consensus-win reproduction: **PASS**
- LLRC-SIMPLE_SELECTOR bootstrap lower bound > 0: **FAIL**
- LLRC beats SIMPLE_SELECTOR on >=5/8 partners: **FAIL (3/8)**
- exactly one 19-AA calibration panel per held-out partner: **PASS**
- zero calibration/evaluation overlap: **PASS**
- protected project final holdout sealed: **PASS**

## Cross-family interpretation with V25 JUN

V25 JUN reached the same conclusion under a different data geometry. LLRC was slightly numerically above the matched simple selector on JUN (`0.615936` vs `0.615261`) but not significantly so, with only 24/52 wins. V26 SH3 gives the reverse tiny numerical ordering (`0.765988` vs `0.766110`) and again no significant LLRC advantage.

Therefore the low-rank SVD factorization is not supported as an essential component across the evidence collected so far.

The supported cross-family mechanism is simpler:

**shared sibling-partner mutation evidence + a small training-selected calibration panel on the new partner + adaptive similarity/ridge weighting of sibling landscapes + prediction of the unmeasured mutation landscape.**

## Decision

**Retire LLRC as the preferred final architecture and promote adaptive calibrated sibling-partner transfer as the simpler primary mechanism.** Preserve all LLRC checkpoints because they led to the result, but do not claim that its low-rank factorization is responsible for the performance gains.

Raw result: `results/v26_sh3_matched_onepanel_baselines_20261010/result.json`.