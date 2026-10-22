# Source-trained internal V49 + real 3D GATv2 + frozen ESM-2 — three-partner evaluation (2026-10-22)

## Executive finding

**A stronger end-to-end source-supervised experiment is now complete. It FAILED to outperform frozen V49 overall.** Unlike the earlier 12-calibration-only pilot, this experiment **trained the internal response projections and gate parameters** using the full 294 experimentally measured JUN mutation responses from **two** structurally known interaction contexts (588 source labels) and then tested on an unseen **third** structured interaction partner, using only the 12 V49 target calibration mutations. All 282 target evaluation mutation responses remained excluded from model optimization and method selection. Every held-out prediction is compared to a re-fitted frozen V49 baseline with access to the same other measured interaction contexts.

Actual published/deposited structural templates, no fabricated complex coordinates:
- PDB **1FOS**, heterodimer JUN/FOS (X-ray): chain E FOS, chain F JUN, 29/29 mutated positions aligned, Cys20→Ser mismatch in both structural chains vs assay, 48 8Å contact edges.
- PDB **1JUN**, JUN/JUN homodimer (NMR model 0): chains A/B, 29/29 mutated positions aligned, 35 8Å contact edges.
- PDB **1T2K**, ATF2/JUN heterodimer (X-ray): chain D ATF2, chain C JUN, 29/29 mutated positions aligned, Cys20→Ser mismatch in both chains, 36 8Å contact edges.

Only these three public partner contexts were used for the real-geometry leave-one-structured-partner-out study. Each has 294 matched mutation responses in the published JUN interaction assay. This **is not independent family replication** and does **not test actual de novo binder generation, folding, stability, docking or laboratory design success**.

## Exact protocol

For target structured context T:
1. **Background:** fit frozen source-only V49 on 49 other public partner contexts excluding all three structural contexts (source training pseudo-targets).
2. **Structural source training:** for each of the TWO other structured partner contexts, V49 receives its own allowed 12 calibration measurements to generate a panel of 294 predicted mutation responses. The neural adapter learns from ALL 294 genuine source response labels for each source context (588 supervised measurements), with correct deposited geometric contact graphs, official pretrained frozen ESM-2 8M, and archived PINDER-initialized original interface GATv2 weights.
3. **New architecture's trainable parameters:** existing GATv2 base scalar gate, V49-to-attention conditioning gate, V49-to-ESM-hidden gate, two V49 response projection matrices, and a 2-parameter response readout. The original ESM-2 pretrained weights and original GATv2 message projections remain frozen. Source training uses AdamW LR=.003, 15 fixed steps, L2 gate regularization and weight decay, three actual random seeds 7/17/27.
4. **Held-out target:** fit separate frozen V49 on the full 51 *other* measured contexts, including the two full structured source partners (so the V49 baseline does not have fewer experimental data). Use ONLY 12 target calibration mutations to generate V49 predictions for all 294 specified mutations. Use target 3D structure and sequence to infer from the source-trained neural predictor. Rank/evaluate only remaining 282 observed target responses.
5. Controls are V49 alone and V49 + simple 12-anchor ESM-2 ridge calibration, plus ablation of internal V49 effects and a per-receiver graph edge-feature shuffle. Output is retrospective and hypothesis-generating only. We deliberately do not select a favorable seed or target condition.

**These V49 baseline numbers differ from the earlier six-fold V49 protocol** because the current experiment uses a target-specific 51-other-context source set instead of leaving out an entire 6-fold group. Compare numbers only within the matched protocol in this report.

## Measured ranking accuracy (Spearman higher is better)

| Third (held-out) partner | Frozen V49 alone | V49 + simple ESM-2 ridge | Source-trained internal, seed 7 | Source-trained internal, seed 17 | Source-trained internal, seed 27 |
|---|---:|---:|---:|---:|---:|
| FOS | **0.949830** | 0.951592 | 0.924727 | 0.924812 | 0.924788 |
| JUN | 0.958736 | 0.958373 | **0.961525** | **0.961288** | **0.961196** |
| ATF2 | **0.725402** | 0.725267 | 0.679564 | 0.679401 | 0.679698 |
| Macro mean (3 contexts) | **0.877989** | ~0.878411 | 0.855272 | 0.855167 | 0.855227 |

Positive result restricted to JUN homodimer: only +0.00246–0.00279 Spearman across three seeds relative to V49. It does **not** compensate for significant harms on FOS and ATF2. Three source-trained seeds reproduce overall underperformance by ~0.0227–0.0228 Spearman.

The **simple calibrated V49+ESM-2 approach remains competitive**, with little additional architectural complexity. Because only three partner contexts are involved, do not attach classical significance/publishability claims to these macro differences.

## Mechanism ablations — what actually learned?

Mean absolute change in held-out numerical prediction scores after disabling internal V49 conditioning versus shuffling geometric edge feature assignment:

| Training seed | Remove internal V49 pathway (macro over 3 contexts) | Shuffle 3D edge-feature registration (macro) |
|---|---:|---:|
| 7 | 0.01823 | 0.0000116 |
| 17 | 0.01546 | 0.0000117 |
| 27 | 0.01553 | 0.0000121 |

**Unlike the earlier gate-only experiment**, source training produced *detectable* V49-conditioned changes inside the real ESM-2 path; however, measurable contribution from actual geometric edge-feature registration remained **~1,000× smaller**. These ablations concern the current feature permutation, **not plausible physical wrong-pose discrimination**. The architecture learned an interaction-response-conditioned perturbation but failed to learn reproducible, beneficial physical interface geometry.

This is a critical negative result for the original proposal: **more labels help the V49-conditioning path become active but do not establish 3D interface utility**. It would be scientifically inappropriate to call this a superior de novo design model.

## Software, provenance, safeguards

Script: `train_source_structures_evaluate_third.py`. Outputs: `source_trained_all3_seed7_seed17.json`, `source_trained_all3_seed27.json`. All source score tables and target structures come from earlier committed public datasets and PDB 1FOS/1JUN/1T2K; the 33 MB public workbook remains external, verified by SHA256. The original V49 source `src/v49_ra_sact_reference.py`, PRs and original sealed holdout remain unchanged.

The three structural contexts are chosen after extensive prior examination of this JUN dataset, so this is **post-hoc exploratory work**, not independent verification. Original interface graph adapter was initialized from a *different PINDER native-masking task*, and only two fully observed partner contexts supervise the new response-aware geometry model per fold. The data can support this restricted mechanism diagnosis, **not** general de novo protein-design claims.

## Reproduce

```bash
export PYTHONPATH=src:.:benchmarks/jun_fos_realpose_internal_20261022
python benchmarks/jun_fos_realpose_internal_20261022/train_source_structures_evaluate_third.py \
  --repo . \
  --workbook /path/to/public/jun_data3.xlsx \
  --out benchmarks/jun_fos_realpose_internal_20261022/source_trained_all3_seed7_seed17.json \
  --steps 15 --lr .003 --seeds 7 17
python benchmarks/jun_fos_realpose_internal_20261022/train_source_structures_evaluate_third.py \
  --repo . \
  --workbook /path/to/public/jun_data3.xlsx \
  --out benchmarks/jun_fos_realpose_internal_20261022/source_trained_all3_seed27.json \
  --steps 15 --lr .003 --seeds 27
```

**Next scientific gate:** No more tuning against these already-visible JUN FOS/JUN/ATF2 target outcomes. Find additional diverse *real* structural-response partner contexts and predeclare a family/context-held-out test of response and geometry utility. A useful successor must first show that correct interface geometry measurably improves a downstream response endpoint beyond (a) V49 and (b) target-sequence-only calibration; only then move on to more expensive de novo design pipelines.
