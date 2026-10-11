# V49 frozen mechanism ablation — preserved result (2026-10-11)

## Status

`V49_FROZEN_MECHANISM_ABLATION_COMPLETE`

This document preserves the successful diagnostic ablation result for the already-frozen V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT) policy. It is mechanism evidence only. It is **not** an architecture search, it does **not** authorize V50/V51 search, and it did **not** open the protected PINDER final holdout.

Source branch: `research/v49-publication-audit-sol2-20261011`

Successful workflow head: `763b054445b0ab2637a3a510a2aeadb9fe2642f3`

GitHub Actions run: `38112886403`

Artifact: `v49-frozen-mechanism-ablation`, artifact id `11691724459`

Artifact ZIP SHA-256: `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`

Machine-readable preserved summary: `results/v49_frozen_mechanism_ablation_20261011/summary.json`

## Failure diagnosis and repair

The first frozen-ablation CI run failed because one exact historical reproduction check was false:

`SH3_always_sact_reproduces_V37 = False`.

The root cause was an audit-helper transcription error, not a change in the frozen scientific protocol. The helper had implemented calibration weighting as `exp(-d_cal / tau - beta*d_seq)` even though the historical V37 operator used the first grid coordinate as the calibration multiplier `kappa`, i.e. `exp(-kappa*d_cal - beta*d_seq)`.

Commit `a7025a5b0401677056015c3577dbb3599403ef8e` restored the historical V37 operator in the audit helper. No scientific threshold, fold, dataset, calibration budget, metric, candidate grid, or protected target was changed. The rerun then passed all exact reproduction checks.

## Exact reproduction checks

All ten checks passed:

- JUN RA-SACT reproduces frozen V49.
- JUN experimental-only reproduces frozen ACST.
- JUN always-on SACT reproduces V36.
- JUN consensus reproduces its reference.
- SH3 RA-SACT reproduces frozen V49.
- SH3 experimental-only reproduces SIMPLE_SELECTOR.
- SH3 always-on SACT reproduces historical V37.
- SH3 consensus reproduces its reference.
- distance-removal aliases are exact.
- protected holdout remained sealed.

`protected_holdout_opened = false`

`posthoc_tuning = false`

## JUN ablation

Macro Spearman:

| Arm | Spearman |
|---|---:|
| RA-SACT | 0.6309003079 |
| Always SACT | 0.6309003079 |
| Regime gate removed | 0.6309003079 |
| Sequence only | 0.6285874740 |
| Experimental only / ACST | 0.6152611202 |
| Calibration only | 0.6128066686 |
| Consensus | 0.6127009802 |

Against matched experimental-only ACST, RA-SACT improves mean Spearman by `+0.0156391877`; paired bootstrap 95% CI `[+0.0081278630, +0.0239528341]`; wins/losses `34/18` over 52 targets.

Sequence-only transfer also improves over ACST by `+0.0133263538`; 95% CI `[+0.0046957825, +0.0222247603]`; wins/losses `34/18`.

Calibration-only transfer does not improve over ACST: `-0.0024544515`; 95% CI `[-0.0081881812, +0.0038984429]`.

Interpretation: in the JUN development regime, the sequence channel accounts for most of the observed transfer advantage. The regime gate itself is behaviorally inactive here because every frozen fold selects the same SACT path; removing the gate produces the same outer predictions as RA-SACT on JUN.

## SH3 ablation

Macro Spearman:

| Arm | Spearman |
|---|---:|
| RA-SACT | 0.7661099865 |
| Experimental only / SIMPLE_SELECTOR | 0.7661099865 |
| Regime gate removed | 0.7648954116 |
| Calibration only | 0.7599612011 |
| Always SACT | 0.7587466262 |
| Consensus | 0.7576501350 |
| Sequence only | 0.7562879555 |

RA-SACT is exactly equal to the experimental-only fallback in SH3, which is the intended frozen behavior when the source-only reliability gate rejects sequence-aware transfer.

Always-on SACT is worse than the experimental-only fallback by `-0.0073633603`; 95% CI `[-0.0116776316, -0.0031207827]`; target wins/losses `3/5`.

Sequence-only transfer is worse by `-0.0098220310`; 95% CI `[-0.0182651189, -0.0011470985]`; target wins/losses `2/6`.

Removing the regime gate while retaining the training-only ACST-vs-SACT inner comparison gives `-0.0012145749` versus the fallback; 95% CI `[-0.0028424426, +0.0003205128]`. This small difference is not separated from zero by the frozen bootstrap interval, but the exact RA-SACT policy still preserves the stronger fallback result.

## Mechanistic conclusion

The frozen ablations support a narrow interpretation of V49:

1. RA-SACT is **not** a universally superior sequence-aware predictor.
2. Sequence-aware transfer is useful in the JUN regime and harmful in the SH3 regime under the frozen setup.
3. The practical value of RA-SACT is therefore its training-only regime-adaptive decision: use sequence-calibrated transfer when source evidence supports it, otherwise revert to the experimental-only calibrated-transfer expert.
4. The JUN gain is mostly associated with the sequence channel, while the SH3 result demonstrates the importance of conservative fallback behavior.
5. These ablations are consistent with the architecture rationale, but they do not by themselves prove worldwide methodological novelty.

## Claim boundary

This result can support a manuscript mechanism claim that V49 combines a beneficial sequence-aware expert with a conservative training-only reliability/fallback policy across heterogeneous regimes. It should **not** be used to claim that sequence weighting, calibrated transfer, mixture-of-experts gating, ESM-based similarity, or low-shot landscape completion are individually novel.

The Rockefeller one-shot external result, exact-mechanism prior-art audit, and independent-family evidence must remain separate lines of evidence. The original protected PINDER final holdout remains sealed.
