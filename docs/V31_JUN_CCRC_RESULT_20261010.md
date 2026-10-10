# V31 JUN/bZIP Covariance-Conditioned Residual Completion — frozen result — 2026-10-10

**FINAL STATUS: `V31_JUN_CCRC_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Frozen study
V31 transferred the V30 mutation-space Covariance-Conditioned Residual Completion (CCRC) mechanism to the independent JUN/bZIP network under the exact V24/V25 low-shot access regime.

The source integrity checks reproduced exactly:
- 52 physical bZIP partner contexts;
- 294 complete JUN single-amino-acid mutation features;
- exactly 12 training-selected calibration mutations per held-out partner;
- 282 evaluation mutations per held-out partner;
- zero calibration/evaluation overlap.

The V30 hyperparameter grid was reused without expansion. CCRC hyperparameters were selected within each outer fold only by leave-one-training-partner-out inner validation.

## Result

| Arm | Macro Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| **CCRC** | **0.616206** | **0.148602** | 0.215385 |
| LLRC / frozen V24 | 0.615936 | 0.150266 | **0.217308** |
| ACST / frozen V25 SIMPLE_SELECTOR | 0.615261 | 0.179934 | 0.213462 |
| zero-target consensus | 0.612701 | 0.186931 | 0.209615 |

20,000-repeat held-out-partner bootstrap, seed `20261010`:
- CCRC: mean `0.616206`, 95% CI `[0.553685, 0.678711]`.
- CCRC − ACST: mean `+0.000945`, 95% CI **`[-0.002652, +0.004768]`**.
- CCRC − LLRC: mean `+0.000270`, 95% CI **`[-0.001208, +0.001794]`**.
- CCRC − consensus: mean `+0.003505`, 95% CI **`[+0.000443, +0.006540]`**.

CCRC beat:
- ACST on **25/52** held-out partners;
- LLRC on **26/52** held-out partners;
- consensus on **32/52** held-out partners.

## Frozen inner selections
- fold 0: CCRC `lambda=1`, `gamma=0.5`; ACST `SOFTMAX tau=100`; LLRC `rank=1, lambda=0.1`.
- fold 1: CCRC `lambda=1`, `gamma=0.25`; ACST `SOFTMAX tau=100`; LLRC `rank=1, lambda=0.1`.
- fold 2: CCRC `lambda=1`, `gamma=0.5`; ACST `SOFTMAX tau=100`; LLRC `rank=1, lambda=0.1`.
- fold 3: CCRC `lambda=1`, `gamma=0.5`; ACST `SOFTMAX tau=100`; LLRC `rank=1, lambda=0.1`.
- fold 4: CCRC `lambda=1`, `gamma=0.25`; ACST `SOFTMAX tau=100`; LLRC `rank=1, lambda=0.1`.
- fold 5: CCRC `lambda=10`, `gamma=0.5`; ACST `FULL_RIDGE lambda=100`; LLRC `rank=1, lambda=0.1`.

## Gate decision
- CCRC positive lower CI > 0: **PASS**.
- CCRC − ACST lower CI > 0: **FAIL**.
- CCRC − LLRC lower CI > 0: **FAIL**.
- CCRC beats ACST on >=31/52: **FAIL (25/52)**.
- CCRC beats LLRC on >=31/52: **FAIL (26/52)**.
- exact V25 ACST macro reproduction: **PASS**.
- exact V24 LLRC macro reproduction: **PASS**.
- exact V24/V25 consensus macro reproduction: **PASS**.
- source integrity/count checks: **PASS**.
- exactly 12 calibration measurements and zero overlap: **PASS**.
- protected final holdout sealed: **PASS**.

Because the matched-baseline superiority criteria fail, V31 is a formal strict-upgrade **FAIL**. No lambda, gamma, split, calibration rule, budget or threshold may be retuned on this checkpoint.

## Interpretation
CCRC is again competitive and slightly numerically higher in Spearman than both ACST and LLRC, and it materially improves centered RMSE relative to ACST/consensus. But the data-rich JUN setting does not rescue a statistically supported rank advantage. Together with V30, this strongly argues that a pure linear covariance-completion mechanism is not a sufficiently large architecture advance.

The positive lesson is narrower: a small target calibration panel consistently contains partner-specific information beyond zero-target consensus, but multiple standard linear transfer mechanisms extract roughly the same rank signal. A next architecture should therefore add genuinely new information or nonlinear inductive structure rather than further reparameterizing the same sibling-landscape linear subspace.

Focused V31 tests: **5 passed**. Full repository suite after scoring: **232 passed, 3 skipped**.

Raw result: `results/v31_jun_ccrc_20261010/result.json`.
