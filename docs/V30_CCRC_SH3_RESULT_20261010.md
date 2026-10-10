# V30 Covariance-Conditioned Residual Completion — frozen SH3 result — 2026-10-10

**FINAL STATUS: `V30_CCRC_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen question
Does mutation-space covariance-conditioned residual completion (CCRC) beat the frozen V26 ACST selector under exactly the same one-panel SH3 access regime?

## Access regime
- Same 8 Myo3 SH3 partner contexts and 58 sites as V23/V26.
- Same four outer folds, with two partners held out per fold.
- Exactly one held-out-partner calibration panel: 19 non-WT amino-acid measurements.
- Same training-only anchor-selection rule as V23/V26.
- Same 52 evaluation sites per held-out partner; calibration and all six anchors excluded from scoring.
- Hyperparameters selected only by leave-one-training-partner-out inner validation.
- Protected project final holdout was not opened.

## Frozen primary result
| arm | Macro panel Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| **CCRC** | **0.772352** | **0.528846** | **0.774038** |
| ACST / V26 SIMPLE_SELECTOR | 0.766110 | 0.514423 | 0.764423 |
| zero-target consensus | 0.757650 | 0.475962 | 0.745192 |

Paired macro Spearman gains:
- CCRC - ACST: **+0.006242**
- CCRC - consensus: **+0.014701**

20,000-repeat bootstrap, seed 20261010:
- CCRC: mean `0.772352`, 95% CI `[0.756549, 0.787859]`.
- ACST: mean `0.766110`, 95% CI `[0.749549, 0.782283]`.
- CCRC - ACST: mean `+0.006242`, 95% CI **`[-0.000430, +0.013301]`**.
- CCRC - consensus: mean `+0.014701`, 95% CI **`[+0.009923, +0.019598]`**.

CCRC beat ACST on **6/8** held-out partners and beat consensus on **6/8**.

## Per-partner Spearman
| partner | CCRC | ACST | consensus |
|---|---:|---:|---:|
| Aim21 | 0.855398 | **0.860290** | 0.828543 |
| Arc18 | **0.852429** | 0.851619 | 0.837888 |
| Bbc1 | **0.834278** | 0.810324 | 0.799966 |
| Bzz1 | **0.586404** | 0.581613 | 0.573617 |
| Lsb3 | **0.704656** | 0.701923 | 0.689001 |
| Osh2 | 0.731039 | 0.736910 | **0.747706** |
| Pan1 | **0.777665** | 0.772807 | 0.747267 |
| Srv2 | **0.836943** | 0.813394 | 0.837213 |

## Training-only selected CCRC hyperparameters
- fold 0: `lambda=0.1`, `gamma=0.5`
- fold 1: `lambda=10`, `gamma=1.5`
- fold 2: `lambda=0.1`, `gamma=0.5`
- fold 3: `lambda=0.1`, `gamma=0.25`

No outer-test information was used for these choices.

## Frozen gate decision
- CCRC positive bootstrap lower bound > 0: **PASS**.
- CCRC - ACST bootstrap lower bound > 0: **FAIL** (`-0.000430`).
- CCRC beats ACST on at least 5/8 partners: **PASS (6/8)**.
- exact V26 ACST macro reproduction: **PASS**.
- exact V26 consensus macro reproduction: **PASS**.
- exactly one 19-AA calibration panel per target: **PASS**.
- zero calibration/evaluation overlap: **PASS**.
- protected final holdout sealed: **PASS**.

Because the paired confidence interval crosses zero, V30 is a formal strict-upgrade **FAIL**. Do not retune this checkpoint after observing the outer results.

## Interpretation
CCRC is the strongest SH3 point estimate seen in this matched one-panel series and its improvement over zero-target consensus is clearly significant. It also wins against ACST on 6/8 partners. However, the prespecified strict claim was superiority to ACST, and that paired confidence interval narrowly includes zero. Therefore CCRC cannot replace ACST as a statistically established architecture upgrade from this checkpoint alone.

The result is still mechanistically informative: transferring the held-out partner's calibration residual through cross-mutation covariance can recover useful target-specific signal without explicitly weighting sibling partners. This is a different prediction route from ACST, but conditional covariance / multivariate ridge is known mathematics, so this result does not establish method-level novelty.

## Verification
- focused V30 tests: **5 passed**.
- full repository suite: **227 passed, 3 skipped**.

Raw result: `results/v30_ccrc_sh3_20261010/result.json`.
