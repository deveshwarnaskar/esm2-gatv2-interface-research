# V37 SACT SH3 independent stress test — frozen result — 2026-10-10

**FINAL STATUS: `V37_SACT_SH3_STRICT_REPLICATION_FAIL`. Novelty claim: NONE. Protected original final holdout remained SEALED.**

## Frozen question
V36 showed a strict JUN/bZIP improvement when sparse target calibration was combined with partner-sequence distance. V37 tested the same sequence-anchored calibrated transfer mechanism on the independent MYO3 SH3 system, where the eight partner proteins are sequence-diverse and non-homologous.

## Access regime
- Exact V23/V26 MYO3 SH3 cohort: 58 sites, 19 non-WT substitutions per site, 8 partner contexts.
- Same four frozen outer folds.
- One training-selected calibration site = exactly 19 held-out-partner measurements.
- Same 52 disjoint evaluation sites per partner.
- Partner sequences from frozen `targets/uniprot.tsv`, SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30`.
- No post-hoc feature/domain/motif changes.

## Primary result
| Arm | Macro panel Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| SACT-SH3 | 0.758747 | 0.483173 | 0.754808 |
| **V26 SIMPLE_SELECTOR** | **0.766110** | **0.514423** | **0.764423** |
| V23 LLRC | 0.765988 | 0.521635 | 0.764423 |
| zero-target consensus | 0.757650 | 0.475962 | 0.745192 |

20,000 paired held-out-partner bootstrap, seed `20261010`:
- SACT-SH3: mean `0.758747`, 95% CI `[0.741565, 0.775637]`.
- SACT-SH3 − SIMPLE_SELECTOR: mean `-0.007363`, 95% CI **`[-0.011678, -0.003121]`**.
- SACT-SH3 − LLRC: mean `-0.007241`, 95% CI `[-0.014777, -0.000055]`.
- SACT-SH3 − consensus: mean `+0.001096`, 95% CI `[-0.007891, +0.010008]`.

SACT-SH3 beat SIMPLE_SELECTOR on only **3/8** held-out partners, LLRC on **3/8**, and consensus on **5/8**.

## Training-only sequence-prior selection
- fold 0: `kappa=100`, `beta=0`
- fold 1: `kappa=10`, `beta=16`
- fold 2: `kappa=10`, `beta=0`
- fold 3: `kappa=100`, `beta=0.5`

Only **2/4** folds selected `beta>0`; the frozen criterion required at least 3/4.

## Frozen gate decision
- positive SACT-SH3 lower CI > 0: **PASS**.
- SACT-SH3 − SIMPLE_SELECTOR lower CI > 0: **FAIL**.
- SACT-SH3 beats SIMPLE_SELECTOR on >=5/8 partners: **FAIL (3/8)**.
- sequence prior selected in >=3/4 folds: **FAIL (2/4)**.
- exact V26 SIMPLE_SELECTOR / LLRC / consensus reproductions: **PASS**.
- exact 19-measurement calibration / 52-site evaluation geometry with zero overlap: **PASS**.
- partner-sequence hash/integrity: **PASS**.
- protected original final holdout sealed: **PASS**.

V37 is therefore a formal independent replication **FAIL**. Do not retune the sequence representation, distance, candidate grid, calibration rule, folds, budget, metric, or gate on this checkpoint.

## Interpretation
V36 remains a valid strict JUN/bZIP development result, but the full-sequence Levenshtein prior does not generalize to the sequence-diverse SH3 partner set. Sequence anchoring appears useful when partner sequence similarity is biologically meaningful (as in the homologous bZIP partner regions) and can be actively harmful or irrelevant when full-length partner sequence distance is a poor proxy for interaction-context similarity.

The strongest surviving general result is still low-shot calibrated sibling-landscape transfer. The sequence prior should be treated as a **regime-dependent optional channel**, not a universal component.

## Verification
- focused V37 tests: **5 passed**.
- full repository suite: **252 passed, 3 skipped**.

Raw result: `results/v37_sact_sh3_20261010/result.json`.
