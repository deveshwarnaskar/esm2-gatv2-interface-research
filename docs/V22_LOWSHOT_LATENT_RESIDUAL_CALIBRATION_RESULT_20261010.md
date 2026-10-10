# V22 Low-Shot Latent Residual Calibration — frozen result — 2026-10-10

**FINAL STATUS: STRICT UPGRADE under the preregistered low-shot SH3 gate.**

**Novelty claim: NONE. Protected original final holdout: SEALED. PR #5, PR #6, V8, V19 negative confirmation, V20 positive consensus checkpoint, V21 useful-survival checkpoint, and all prior results remain preserved.**

## Frozen access regime

V22 was frozen before any outer score was read. For each held-out partner:

- six calibration sites were selected using only the six training partners, by highest mean cross-partner mutation variance;
- the held-out partner then supplied exactly those 6 complete 19-AA mutation panels = **114 target-specific measurements**;
- those six sites were excluded completely from evaluation;
- the remaining **52 sites / 988 mutation measurements** were predicted;
- the protected original project final holdout was never opened.

The architecture learns a low-rank mutation-residual basis from sibling partners, infers the new partner's latent coefficients from the six calibration panels using ridge regression, reconstructs the remaining mutation landscape, and optionally allows a ProteinMPNN P0 blend. Hyperparameters were selected only by leave-one-training-partner-out inner validation.

## Result on the exact same 52 evaluation sites

| Arm | Macro panel Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| **V22 LLRC** | **0.770947** | **0.533654** | **0.778846** |
| plain sibling-partner consensus | 0.757650 | 0.475962 | 0.745192 |
| frozen ProteinMPNN P0 | 0.366878 | 0.264423 | 0.459135 |

20,000-repeat partner-stratified bootstrap:

- V22: mean `0.770947`, 95% CI `[0.754862, 0.786614]`
- V22 - consensus: mean **`+0.013297`**, 95% CI **`[+0.007865, +0.018678]`**
- V22 - P0: mean `+0.404070`, 95% CI `[+0.378728, +0.429488]`

V22 beat same-site consensus in **6/8 held-out partners** and beat P0 in **8/8**.

## Outer-fold selected models

All four outer folds selected the actual LLRC model; none fell back to consensus or P0:

- fold 0 (Aim21, Lsb3): rank 2, lambda 0.1, beta 0
- fold 1 (Arc18, Osh2): rank 4, lambda 0.1, beta 0
- fold 2 (Bbc1, Pan1): rank 4, lambda 0.1, beta 0
- fold 3 (Bzz1, Srv2): rank 3, lambda 1.0, beta 0

The frozen ProteinMPNN blend was never selected (`beta=0` in every fold). The gain therefore comes from low-shot recovery of partner-specific experimental residual structure, not from P0.

Training-only selected anchor sites (1-based):

- fold 0: 16, 45, 14, 32, 17, 1
- fold 1: 45, 16, 1, 10, 14, 4
- fold 2: 16, 45, 32, 53, 14, 17
- fold 3: 17, 32, 53, 7, 16, 54

## Frozen checks

All strict criteria passed:

- positive V22 bootstrap lower bound: PASS
- V22-P0 bootstrap lower bound > 0: PASS
- V22-consensus bootstrap lower bound > 0: PASS
- V22 beats consensus for at least 5/8 partners: PASS (6/8)
- exactly six calibration sites per target: PASS
- zero calibration/evaluation overlap: PASS
- normalized-distribution invariant: PASS
- protected final holdout sealed: PASS

Focused tests before scoring: **6 passed**.

Full repository tests after scoring: **212 passed, 3 skipped**.

## Interpretation

V22 is the first successor after V20 that provides a statistically supported improvement over the strong sibling-partner consensus. The mechanistic result is clear: the mutation landscape contains a shared cross-partner component plus a lower-dimensional partner-specific residual that can be estimated from a small informative calibration panel.

This is a **low-shot partner-adaptation architecture**, not a cold-start de-novo binder designer. It requires 114 target-specific mutation measurements, about **10.3%** of the full 1102-mutation landscape, before predicting the remaining 89.7%.

Do not compare the raw `0.770947` directly with BA-DDG, StaB-ddG, ProteinGuide or other published numbers from different tasks/splits. A same-benchmark port is required for a superiority claim against those systems.

## Decision

**Keep V22 as the current leading architecture checkpoint. Do not retune this frozen SH3 gate.**

The next evidence priority is independent-family replication or a measurement-budget study frozen on a fresh branch, not post-hoc tuning of these 52-site outer results.

Raw result: `results/v22_llrc_sh3_20261010/result.json`.