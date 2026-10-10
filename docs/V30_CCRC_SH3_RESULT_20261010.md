# V30 Covariance-Conditioned Residual Completion — frozen SH3 result — 2026-10-10

**FINAL STATUS: `V30_CCRC_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remains SEALED.**

## Frozen comparison
V30 tested a mutation-space residual-completion mechanism under the exact V23/V26 one-panel SH3 access regime. Each held-out partner exposed exactly one complete 19-AA calibration panel. The same six training-only anchors were excluded from evaluation, leaving the same 52 scored sites per partner as V23/V26.

CCRC did not weight sibling partners. It learned a regularized mapping from calibration-mutation residuals to the full residual field using only the outer-training sibling partners. Lambda and residual amplitude gamma were selected by leave-one-training-partner-out inner validation only.

## Result

| Arm | Macro Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| **CCRC** | **0.772352** | **0.528846** | **0.774038** |
| ACST / frozen V26 SIMPLE_SELECTOR | 0.766110 | 0.514423 | 0.764423 |
| zero-target consensus | 0.757650 | 0.475962 | 0.745192 |

20,000-repeat bootstrap, seed `20261010`:

- CCRC: mean `0.772352`, 95% CI `[0.756549, 0.787859]`.
- CCRC − ACST: mean **`+0.006242`**, 95% CI **`[-0.000430, +0.013301]`**.
- CCRC − consensus: mean **`+0.014701`**, 95% CI **`[+0.009923, +0.019598]`**.

CCRC beat ACST on **6/8** held-out partner identities and beat consensus on **6/8**.

## Per-partner CCRC versus ACST Spearman

| Partner | CCRC | ACST | Delta |
|---|---:|---:|---:|
| Aim21 | 0.855398 | 0.860290 | -0.004892 |
| Arc18 | 0.852429 | 0.851619 | +0.000810 |
| Bbc1 | 0.834278 | 0.810324 | +0.023954 |
| Bzz1 | 0.586404 | 0.581613 | +0.004791 |
| Lsb3 | 0.704656 | 0.701923 | +0.002733 |
| Osh2 | 0.731039 | 0.736910 | -0.005870 |
| Pan1 | 0.777665 | 0.772807 | +0.004858 |
| Srv2 | 0.836943 | 0.813394 | +0.023549 |

## Frozen inner selections
- fold 0: `lambda=0.1`, `gamma=0.5`
- fold 1: `lambda=10`, `gamma=1.5`
- fold 2: `lambda=0.1`, `gamma=0.5`
- fold 3: `lambda=0.1`, `gamma=0.25`

Frozen ACST selections reproduced V26 exactly:
- fold 0: `FULL_RIDGE`, lambda `1`
- fold 1: `SOFTMAX`, tau `10`
- fold 2: `FULL_RIDGE`, lambda `10`
- fold 3: `SOFTMAX`, tau `100`

## Gate decision
- CCRC positive lower CI > 0: **PASS**.
- CCRC − ACST lower CI > 0: **FAIL**.
- CCRC beats ACST on >=5/8 partners: **PASS (6/8)**.
- V26 ACST macro reproduction: **PASS**.
- V26 consensus macro reproduction: **PASS**.
- exactly 19 calibration measurements: **PASS**.
- zero calibration/evaluation overlap: **PASS**.
- protected final holdout sealed: **PASS**.

Because the paired superiority confidence interval crosses zero, V30 is a formal strict-upgrade **FAIL**. No lambda, gamma, split, anchor rule, budget or threshold may be retuned on this checkpoint.

## Interpretation
CCRC is not a dead direction: it is numerically stronger than ACST, wins on six of eight partners, and significantly improves over the no-target consensus. However, the evidence does not establish that the mutation-space covariance mechanism is reliably better than the simpler ACST baseline on SH3.

The result is consistent with a plausible sample-size limitation: SH3 provides only six outer-training sibling partners, so estimating a 19-dimensional calibration-to-residual covariance map is data-poor. This observation is descriptive and is not permission to retune V30.

A scientifically distinct next test, if pursued, should exploit a data-rich independent family such as JUN/bZIP where each outer fold has roughly fifty sibling contexts. That must be frozen as a new checkpoint before scoring and compared against matched ACST under the same 12-measurement V24/V25 access regime.

Focused V30 tests: **5 passed**. Full repository suite after scoring: **227 passed, 3 skipped**.

Raw result: `results/v30_ccrc_sh3_20261010/result.json`.
