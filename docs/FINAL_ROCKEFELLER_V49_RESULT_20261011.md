# Rockefeller V49 final confirmation result — 2026-10-11

## Decision

**`FINAL_CONFIRMATION_PASS`** under the frozen Rockefeller preregistration. This is a prospective external-context confirmation of the frozen V49 RA-SACT policy, not evidence that the sequence-aware SACT expert should always be used.

The one-shot repair workflow was run only after documenting a pre-outcome SHA-256 transcription defect. The frozen scorer and tests were unchanged from implementation commit `ab2e9aa1f0b6994dafebe6ccf9c22fb9572ac8bf`. The exact pinned Rockefeller outcome object was downloaded only after all representation hashes passed.

Workflow run: `38081174918`  
Head commit before scoring: `6ea038b606668fd5a2550b569c254aeba64a25cd`  
Artifact: `11680272398` (`sha256:9fd58b4e2bb52d61ef3c0f5f4a6bc0e0171c6ab85c1f1372aa45eb6c08bbb32d`)

## Frozen target and budget

- Target context: `C144`
- Source contexts: `C105`, `LY-CoV016`, `C002`, `C121`, `C135`, `C110`
- Target calibration labels: `19`
- Evaluation mutations: `1927`
- Evaluation RBD positions: `174`
- Post-score tuning: **false**
- Original protected PINDER holdout opened: **false**

## Training-only regime decision

The training-only Mantel gate was **ineligible**:

- rho: `-0.007142857142857141`
- one-sided p: `0.40931813637272546`
- permutations: `5000`

The inner selectors were:

- ACST: `KNN(k=2)`, inner score `0.26095105536769564`
- SACT: `tau=0.1, beta=0.0`, inner score `0.24442740972320295`

Therefore the frozen RA-SACT policy selected **ACST**, exactly as intended for an unsupported sequence-transfer regime.

## Prospective C144 performance

| Metric | V49 RA-SACT | Matched ACST |
| --- | ---: | ---: |
| Spearman | `0.41087443383105116` | `0.41087443383105116` |
| Centered RMSE | `0.1045070549866008` | `0.1045070549866008` |
| Top-50 overlap | `0.68` | `0.68` |

Because the gate selected ACST, `RA-SACT - ACST` Spearman was exactly `0.0`, with bootstrap 95% CI `[0.0, 0.0]`.

The RA-SACT Spearman bootstrap 95% CI was `[0.33157029755668427, 0.48830304759308873]`, using `20,000` RBD-position bootstrap repetitions with seed `20261011`.

## Interpretation

This result validates the **regime-adaptive policy behavior** on a separately qualified external antibody-escape landscape: when source-only evidence does not support sequence-aware transfer, V49 refuses that expert and falls back to the matched experimental-only ACST predictor. It therefore confirms the protective/fallback half of the architecture prospectively.

It does **not** show an external advantage over ACST on C144, because V49 deliberately chose ACST and produced identical predictions. The earlier JUN development evidence remains the evidence for the sequence-aware branch improving over ACST in an eligible regime. The Rockefeller result adds independent evidence that the training-only gate can correctly suppress the sequence branch without any post-outcome tuning.

No V50 search is justified by this result. The next work is exact-mechanism novelty review, evidence consolidation, and publication-ready architecture documentation while preserving this frozen architecture and all negative results.
