# V49 manuscript mechanism-ablation addendum — 2026-10-11

**Use:** paper-facing text/table material derived only from the successful frozen diagnostic. This document is not architecture search and does not authorize retuning.

## Suggested Results subsection — Frozen mechanism ablation

To separate the contributions of the transfer channels from the regime policy, we ran a pre-specified frozen ablation diagnostic that preserved the original outer folds, calibration geometry, candidate grids, source-only Mantel gate, training-only selection rules and protected-holdout sealing. The diagnostic evaluated RA-SACT against experimental-only transfer, always-on SACT, source consensus, sequence-only weighting, calibration-only weighting and removal of the regime gate. An initial audit run exposed a transcription error in a historical V37 helper: the first SACT grid coordinate had been applied as a divisor rather than the historical calibration multiplier. Restoring the historical operator was a reproduction repair only; no threshold, fold, calibration budget, candidate grid, outcome or target selection changed. The repaired workflow reproduced all frozen references and completed successfully.

In JUN/bZIP, RA-SACT and always-on SACT both reached macro Spearman `0.6309003079`, compared with `0.6152611202` for matched experimental-only ACST. The paired RA-SACT-minus-ACST improvement was `+0.0156391877` with 95% bootstrap CI `[+0.0081278630, +0.0239528341]` and wins/losses `34/18` across 52 held-out targets. Sequence-only transfer retained most of this improvement (`0.6285874740`; delta `+0.0133263538`, 95% CI `[+0.0046957825, +0.0222247603]`), whereas calibration-only transfer did not improve over ACST (`0.6128066686`; delta `-0.0024544515`, 95% CI `[-0.0081881812, +0.0038984429]`). Removing the regime gate produced the same outer predictions as RA-SACT in JUN because all frozen folds already admitted the sequence-aware path.

In MYO3 SH3, the pattern reversed. RA-SACT exactly matched the experimental-only SIMPLE_SELECTOR at macro Spearman `0.7661099865`. Always-on SACT fell to `0.7587466262`, a delta of `-0.0073633603` with 95% CI `[-0.0116776316, -0.0031207827]`, and sequence-only transfer fell to `0.7562879555`, a delta of `-0.0098220310` with 95% CI `[-0.0182651189, -0.0011470985]`. Calibration-only transfer reached `0.7599612011`. Removing the regime gate while retaining source-only inner ACST-versus-SACT comparison yielded `0.7648954116`, a small delta of `-0.0012145749` whose 95% CI `[-0.0028424426, +0.0003205128]` crossed zero.

Together, these ablations support a regime-dependent interpretation rather than universal sequence benefit. In JUN, most of the measured transfer gain is associated with the sequence channel. In SH3, sequence-aware transfer is harmful under the frozen setup and the conservative source-only gate protects the stronger experimental-only fallback. The ablation therefore supports the stated role of RA-SACT as a policy for conditionally admitting sequence-informed transfer rather than as a universally superior sequence-aware predictor.

## Suggested paper table

| System | Arm | Macro Spearman | Delta vs matched experimental-only reference | 95% CI for delta | Interpretation |
| --- | --- | ---: | ---: | --- | --- |
| JUN/bZIP | RA-SACT | `0.6309003079` | `+0.0156391877` | `[+0.0081278630,+0.0239528341]` | positive sequence-transfer regime |
| JUN/bZIP | Sequence only | `0.6285874740` | `+0.0133263538` | `[+0.0046957825,+0.0222247603]` | most JUN gain retained |
| JUN/bZIP | Calibration only | `0.6128066686` | `-0.0024544515` | `[-0.0081881812,+0.0038984429]` | no improvement over ACST |
| JUN/bZIP | ACST | `0.6152611202` | `0` | — | matched reference |
| MYO3 SH3 | RA-SACT | `0.7661099865` | `0` | exact equality | protected fallback |
| MYO3 SH3 | Always SACT | `0.7587466262` | `-0.0073633603` | `[-0.0116776316,-0.0031207827]` | significant negative transfer |
| MYO3 SH3 | Sequence only | `0.7562879555` | `-0.0098220310` | `[-0.0182651189,-0.0011470985]` | significant negative transfer |
| MYO3 SH3 | Gate removed | `0.7648954116` | `-0.0012145749` | `[-0.0028424426,+0.0003205128]` | CI crosses zero |
| MYO3 SH3 | SIMPLE_SELECTOR | `0.7661099865` | `0` | — | matched reference |

## Provenance

- frozen diagnostic workflow head: `763b054445b0ab2637a3a510a2aeadb9fe2642f3`;
- successful Actions run: `38112886403`;
- successful job: `114391931517`;
- artifact: `v49-frozen-mechanism-ablation`;
- artifact ID: `11691724459`;
- artifact digest: `sha256:6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`;
- preserved machine-readable summary: `results/v49_frozen_mechanism_ablation_20261011/summary.json`;
- preserved full interpretation: `docs/V49_FROZEN_MECHANISM_ABLATION_RESULT_20261011.md`;
- protected holdout opened: `false`;
- post-hoc tuning: `false`.

## Claim control

This ablation supports a mechanism-level claim about conditional sequence transfer and conservative fallback. It does not establish that sequence weighting, low-shot transfer, Mantel testing, mixture/gating, source selection, calibration weighting or negative-transfer avoidance are individually novel, and it does not establish worldwide novelty for RA-SACT.
