# V49 RA-SACT final evidence table — 2026-10-11

This table separates evidence that supports the final policy from negative checkpoints that define its limits. Negative results are part of the architecture justification and must not be deleted.

## Core matched evidence

| Checkpoint | System / regime | Target calibration | Primary comparison | Primary result | Statistical / gate result | Interpretation |
|---|---|---:|---|---:|---|---|
| V25 | JUN/bZIP | 12 mutations | ACST vs consensus / LLRC family | ACST `0.615261` Spearman | matched low-shot protocol | establishes strong experimental-only calibrated-transfer core |
| V36 | JUN/bZIP | 12 mutations | SACT vs ACST | `0.630900` vs `0.615261`; delta `+0.015639` | 95% CI `[+0.008128,+0.023953]`; wins `34/52` | sequence prior is genuinely useful in this homologous regime |
| V37 | MYO3 SH3 | 19 AA measurements | always-on SACT vs simple calibrated selector | `0.758747` vs `0.766110`; delta `-0.007363` | 95% CI approximately `[-0.011678,-0.003121]` | sequence prior can cause significant negative transfer |
| V38 | MYO3 SH3 | same matched budget | ESM-2-anchored transfer vs simple selector | `0.763871` vs `0.766110`; delta `-0.002239` | CI crosses zero | replacing raw sequence distance with ESM-2 does not establish a robust SH3 upgrade |
| V39 | ParE3/ParD3 | frozen low-shot protocol | reliability-gated ESM-2 prior vs ACST | gate rejected auxiliary prior in `36/36` outer contexts | exact ACST fallback | establishes training-only reliability-gating principle |
| V49 R1 | JUN/bZIP | 12 mutations | RA-SACT vs ACST | `0.6309003079` vs `0.6152611202` | gate eligible `6/6`; sequence selected `6/6`; delta CI `[0.0081278630,0.0239528341]`; wins `34/52` | final policy retains the positive sequence regime |
| V49 R1 | MYO3 SH3 | 19 AA measurements | RA-SACT vs SIMPLE_SELECTOR | both `0.7661099865` | gate ineligible `4/4`; exact prediction equality | final policy removes the previously observed sequence-transfer harm |
| Rockefeller prospective confirmation | SARS-CoV-2 RBD / antibody escape, target C144 | 19 mutations | RA-SACT vs matched ACST | both `0.4108744338` | source-only gate `rho=-0.0071428571`, `p=0.4093181364`; ineligible; RA CI `[0.3315702976,0.4883030476]` | external context confirms protective fallback behavior without post-score tuning |

## Important non-promoted results

| Checkpoint | Result | Why it is not the final architecture |
|---|---|---|
| LLRC/SVD family | useful low-shot signal but no dependable advantage over simpler transfer | complexity not justified by matched evidence |
| V30 CCRC SH3 | `0.772352` vs ACST `0.766110`, delta `+0.006242`, wins `6/8` | paired 95% CI `[-0.000430,+0.013301]` crosses zero; strict upgrade failed |
| JUN rank/magnitude successor (SPRT line) | centered RMSE improved (`0.123660` vs SACT `0.151706`) | preregistered rank metric worsened significantly (`0.626847` vs `0.630900`; delta CI `[-0.006637,-0.001511]`) |
| ESM-2 SH3 prior | no robust improvement | demonstrates PLM similarity is not a universal replacement for empirical calibration |
| unrestricted architecture search | many negative variants preserved in repository | V47 stop conditions explicitly disallow endless post-hoc successor search |

## V49 frozen R1 checklist

All ten frozen R1 requirements passed in GitHub Actions run `38077871933` after verification-only repair of a historical V37 reference-reproduction bookkeeping mismatch. The repair did not change V49 predictions, gates, candidate grids, folds, budgets, metrics or thresholds.

1. reference metrics reproduce — **PASS**
2. calibration/evaluation geometry unchanged — **PASS**
3. source/sequence integrity — **PASS**
4. protected original final holdout sealed — **PASS**
5. JUN sequence gate eligible in >=4/6 — **PASS (`6/6`)**
6. JUN sequence expert selected in >=4/6 — **PASS (`6/6`)**
7. JUN RA-SACT minus ACST bootstrap lower bound >0 — **PASS**
8. JUN RA-SACT beats ACST on >=31/52 — **PASS (`34/52`)**
9. SH3 sequence gate ineligible 4/4 — **PASS (`4/4`)**
10. SH3 exact SIMPLE_SELECTOR reproduction — **PASS**

## Rockefeller prospective confirmation checklist

- candidate family qualified without target outcome access — **PASS**
- target chosen before outcome access (`C144`) — **PASS**
- 19-label support rule frozen before target outcome access — **PASS**
- source-only sequence-reliability gate frozen — **PASS**
- exact outcome object SHA-256 pinned — **PASS**
- pre-outcome representation-hash transcription defect documented before outcome release — **PASS**
- frozen scorer/tests unchanged during repair — **PASS**
- one-shot repaired workflow completed — **PASS**
- result status — **`FINAL_CONFIRMATION_PASS`**
- post-score tuning — **false**
- original protected PINDER holdout opened — **false**

## Evidence-strength conclusion

The strongest supported architecture-level conclusion is asymmetric:

- **positive branch evidence:** JUN proves that sequence-aware calibrated transfer can add rank information beyond ACST when the source-only sequence/landscape relationship is reliable;
- **protection evidence:** SH3 and prospective Rockefeller show that the source-only gate can reject sequence transfer and return the empirical calibrated baseline exactly when the sequence relationship is unsupported.

Rockefeller does not prove a new external performance gain over ACST; it prospectively confirms the fallback decision. Therefore the paper should claim **adaptive reliability and negative-transfer avoidance**, not universal superiority.
