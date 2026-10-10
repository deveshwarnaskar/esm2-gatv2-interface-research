# V24 JUN LLRC independent-family replication — frozen result — 2026-10-10

**FINAL STATUS: INDEPENDENT REPLICATION PASS under the preregistered JUN/bZIP low-shot gate.**

**Novelty claim: NONE. Protected original project final holdout: SEALED. V19 negative results, V20/V22/V23 positive checkpoints, PR #5, PR #6 and V8 remain preserved.**

## Frozen protocol

V24 was frozen before any outer score was read. It transferred the V22 Low-Shot Latent Residual Calibration (LLRC) mechanism from the Myo3 SH3 network to the independent JUN/bZIP interaction network from Bendel et al., Nature Communications 2024 (DOI `10.1038/s41467-024-53195-4`).

The already-validated source loader and exact SHA-256 pins were reused. The frozen common matrix contained exactly:

- **52 physical bZIP partner contexts**;
- **294 canonical JUN single-amino-acid substitutions** measured completely across those 52 contexts.

For each outer fold, V24 learned only from the training partner identities:

1. cross-partner consensus mutation vector;
2. residual matrix around that consensus;
3. a low-rank SVD residual basis;
4. training-only mutation-variance ranking;
5. the top **12 mutation measurements** as the new-partner calibration set;
6. ridge inference of the new partner latent residual coefficients;
7. prediction of the remaining **282 unobserved mutations**.

The 12 calibration mutations were excluded completely from evaluation. Rank/ridge hyperparameters and consensus fallback were selected only by leave-one-training-partner-out inner validation. The protected project final holdout was never opened.

## Result

| Arm | Macro partner Spearman | Centered RMSE | Top-10 overlap |
|---|---:|---:|---:|
| **V24 LLRC** | **0.615936** | **0.150266** | **0.217308** |
| sibling-partner consensus | 0.612701 | 0.186931 | 0.209615 |

Partner-stratified bootstrap, 20,000 repeats, seed `20261010`:

- V24: mean `0.615936`, 95% CI `[0.554128, 0.677798]`
- V24 - consensus: mean **`+0.003235`**, 95% CI **`[+0.000611, +0.005893]`**

V24 beat consensus on **33 of 52 held-out partner identities**. The frozen requirement was at least 31 of 52.

The improvement in rank correlation is modest, but the paired confidence interval is entirely above zero and both secondary metrics also move in the favorable direction.

## Frozen checks

All preregistered strict criteria passed:

- positive V24 bootstrap lower bound > 0: **PASS**
- V24-consensus bootstrap lower bound > 0: **PASS**
- V24 beats consensus on >=31/52 held-out partners: **PASS (33/52)**
- exactly 12 target-specific calibration mutations per held-out partner: **PASS**
- zero calibration/evaluation overlap: **PASS**
- source integrity/count checks: **PASS**
- protected original final holdout sealed: **PASS**

Focused implementation tests had already passed before scoring on the authorized machine: **5 passed**.

The final scored replication was independently executed on GitHub Actions after the remote workstation disconnected. The workflow re-downloaded the public JUN Supplementary Data 3 workbook and partner table, verified the exact frozen SHA-256 hashes, executed the already-frozen V24 script, and committed only the machine-readable result. GitHub Actions run `38037968460` completed successfully.

## Interpretation

This result materially changes the confidence in the mechanism.

The SH3 result alone could have been a family-specific property. V24 shows the same qualitative mechanism on an independent bZIP family with a very different data geometry: a strong mutation effect shared across partners plus a lower-dimensional partner-specific residual that can be estimated from a small calibration set.

The effect size is much smaller on JUN (`+0.00324` Spearman over consensus) than on the SH3 low-shot studies, so this should not be represented as a universal large improvement. What replicated is the **direction and statistical support of the low-shot latent-residual correction**, not the magnitude.

The result is also consistent with the original JUN study's biological conclusion that most mutation effects are broadly shared among partners while a smaller partner-specific component controls specificity. V24 turns that structure into a predictive low-shot calibration procedure.

## Current architecture evidence stack

- **V20:** strong sibling-partner consensus signal on SH3 (`0.753717`).
- **V22:** 6-panel LLRC significantly improves over same-site consensus (`0.770947`, delta `+0.013297`).
- **V23:** measurement compression shows only **1 full AA panel = 19 measurements** can still significantly beat SH3 consensus (`0.765988`, delta `+0.008338`, 95% CI above zero).
- **V24:** independent JUN/bZIP replication with 12 individual calibration mutations significantly beats consensus across 52 partner contexts (`0.615936`, delta `+0.003235`, 33/52 wins).

Together, these support LLRC as the current leading architecture/mechanism checkpoint for **low-shot partner-specific mutation-landscape adaptation**.

## Scope and claim boundary

This is not a cold-start de-novo binder designer: it assumes sibling-partner mutation data and a small experimental calibration set on the new partner. It should be described as a low-shot adaptation / mutation-landscape completion architecture.

Do not claim that the raw V24 score is superior to BA-DDG, StaB-ddG, ProteinGuide, FSFP or other methods evaluated under different benchmarks and access regimes. Same-benchmark ports are required for that claim.

Do not claim worldwide novelty yet. Few-shot protein-fitness prediction, multi-source DMS transfer, shared-versus-specific mutation decomposition, and latent-variable modeling all have substantial prior art. An exact-mechanism audit is still required before any novelty wording.

## Decision

**Promote LLRC (V22/V23 mechanism, independently supported by V24) to the current primary architecture candidate. Do not retune the frozen SH3 or JUN gates.**

The next highest-value work is a same-access-regime comparison against close prior methods and/or an exact-mechanism novelty audit, rather than another architecture search.

Raw result: `results/v24_jun_llrc_independent_replication_20261010/result.json`.