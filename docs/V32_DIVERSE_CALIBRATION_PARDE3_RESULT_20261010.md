# V32 Diverse Calibration Probe Selection — ParE3/ParD3 frozen result — 2026-10-10

**FINAL STATUS: `V32_DIVERSE_CALIBRATION_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen question
Could the exact same 19-measurement ACST budget improve if calibration mutations were selected by deterministic diverse/pivoted-Gram-Schmidt context geometry instead of V29's 19 highest-variance mutations?

The strict head-to-head used the preregistered common blind set: every mutation observed by either calibration rule was removed before scoring both arms.

## Primary common-blind result
| Arm | Macro Spearman | Centered RMSE | Top-50 overlap |
|---|---:|---:|---:|
| V29 variance-probe ACST | **0.429954** | **0.315819** | **0.153889** |
| V32 DCAL | 0.423499 | 0.318994 | 0.143889 |
| zero-target consensus | 0.401034 | 0.501150 | 0.088889 |

Paired DCAL − V29 ACST Spearman gain: **-0.006455**.

20,000-repeat held-out-background bootstrap, seed `20261010`:
- DCAL: mean `0.423499`, 95% CI `[0.322494, 0.529774]`.
- V29 ACST: mean `0.429954`, 95% CI `[0.328666, 0.536552]`.
- DCAL − V29 ACST: mean `-0.006455`, 95% CI **`[-0.021082, +0.008638]`**.
- common-blind consensus: mean `0.401034`, 95% CI `[0.296653, 0.512753]`.

DCAL beat V29 ACST on only **16/36** held-out backgrounds; the frozen threshold was 22/36.

## Operational own-unmeasured result
Each arm was also scored on its own 1,912 mutations remaining after spending exactly 19 target measurements:

| Arm | Spearman | Centered RMSE | Top-50 overlap |
|---|---:|---:|---:|
| V29 variance-probe ACST | **0.432863** | **0.321123** | **0.152778** |
| V32 DCAL | 0.427562 | 0.323648 | 0.142778 |

The V29 ACST operational macro reproduced exactly.

## Frozen gate decision
- DCAL positive bootstrap lower bound > 0: **PASS**.
- DCAL − V29 ACST lower bound > 0: **FAIL**.
- DCAL beats V29 ACST on >=22/36 backgrounds: **FAIL (16/36)**.
- exact V29 ACST operational macro reproduction: **PASS**.
- exact historical V29 29/36 consensus-win count: **PASS**.
- exactly 19 calibration values per arm and own evaluation sizes valid: **PASS**.
- common blind set has zero overlap with either calibration panel: **PASS**.
- source/cohort invariants: **PASS**.
- protected final holdout sealed: **PASS**.

Therefore V32 is a formal strict-upgrade **FAIL**. The probe-selection rule, budget, thresholds and metric must not be retuned on this checkpoint.

## Interpretation
The result rejects the hypothesis that simply making the 19 calibration mutations geometrically diverse improves ParE3/ParD3 low-shot transfer. The original highest-variance panel remains the better frozen choice in this system. This closes a plausible experimental-design improvement without weakening the underlying V29 ACST replication.

More broadly, active-learning/optimal-design mathematics is established prior art; even a positive V32 would not have established algorithmic novelty. The important surviving phenomenon remains low-shot interaction-context landscape transfer itself.

Raw result: `results/v32_diverse_calibration_pard3_20261010/result.json`.
