# Internal V49 + 3D GATv2 + ESM-2: real JUN/FOS structural-template evaluation (2026-10-22)

## Executive result

**Completed actual evaluation, but no rank improvement.** Tested the prior internal V49-conditioned `V49InternalGATv2` model using the published 1FOS c-Fos/c-Jun X-ray complex as a **closely aligned 3-D structural template**, measured public JUN mutation responses with partner FOS, and a source-only frozen V49 predictor calibrated on 12 FOS mutations. The frozen ESM-2 8M and legacy PINDER-trained target-interface GATv2 checkpoint were used. A small supervised response head and two V49 conditioning gates were optimized using only the 12 FOS calibration measurements. Held-out 282 FOS mutation response scores were used only after fitting.

**Main finding:** V49 was an exceptionally strong ranker on this particular previously published FOS context (Spearman 0.955806); adding ESM-2, real 3D interface geometry and internally connected response-conditioning gates did **not** improve held-out ranks. A simple external ridge calibration on ESM-2 sequence logits improved numerical mean absolute error more than the internally conditioned model. Both internally trained response and graph-geometry changes contributed extremely little to the final predictions.

This is **not a prospective de novo protein-design benchmark**, not evidence of improved stability or docking, and not independent replication. It uses the familiar JUN development dataset, plus one protein partner and a non-exact structural template. The original project reserved final holdout and frozen V49 reference were not modified or accessed.

## Real experimental inputs

- Experimental JUN mutation-response matrix: 52 partners, 294 matched mutation identities, 62-amino-acid JUN reference; public source `jun_data3.xlsx` (SHA256 `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`).
- Real deposited X-ray structure **RCSB PDB 1FOS** (<https://www.rcsb.org/structure/1FOS>), first heterodimer chains E (FOS) and F (JUN). This is a DNA-bound bZIP complex, and **the structure does not exactly match the experimental assay constructs**. Both the assay JUN and assay FOS have Cys at aligned construct residue 20, while the deposited structure carries Ser at this aligned site. These mismatches and source provenance are recorded explicitly.
- Sequence alignment map is residue-verified before any graph construction. All **29** mutant positions map to resolved experimental CA coordinates, although only **17** assayed positions contact FOS within an 8 Å CA cutoff. The resolved graph has **48** target-to-binder edges; unresolved residues have no invented 3-D coordinates or edges.
- JUN/FOS interaction measurements originally use a BindingPCA experimental response endpoint, not folding stability; see `The genetic architecture of protein interaction affinity and specificity`, Nature Communications (2024), <https://doi.org/10.1038/s41467-024-53195-4>.
- Frozen V49 outer fold: FOS partner index 29, fold 5. Fit source-only V49 on other partner-context folds (NOT on FOS held-out labels), choose its existing 12 target calibration anchors, predict 294 mutation effects, evaluate 282 remaining effects. Frozen V49 FOS score 0.9558061751705181 was verified exactly against the existing archived public official V49 scorer.
- Known, unmasked JUN reference is supplied to pretrained ESM-2, making its per-position mutant minus native logits a **known-reference variation score**, not the project's earlier masked native-reconstruction experiment. This avoids wildtype-leak concerns for the task being evaluated but means no masked-residue prediction accuracy or de novo sequence generation is measured.

## Mechanism under real data

`src/interface_esm/v49_internal_adapter.py` was implemented and tested in parent commit `90d7da8`. It maps the 294 V49 source-derived numeric mutation predictions (aligned to the binder wildtype and 20 possible substitutions) into graph-receiver features. Those modify GATv2 attention logits inside the actual **3D 1FOS interface graph** and independently perturb an internal ESM-2 hidden state consumed by later frozen Transformer blocks.

The legacy interface adapter inherited original pretrained state from `results/pilot_checkpoints/gatv2-7/best.pt` (trained in an unrelated tiny PINDER masked-native experiment). For this test it is *frozen*; new response embed and hidden projections are randomly initialized and frozen (an intentionally low-data approach, not a pretrained domain expert). Three gates/paths exist; two new V49 gates and a 2-parameter scalar residual calibration head are fit with Adam at fixed LR=0.015 for 15 steps, using only 12 target calibration mutations. This avoids training tens of thousands of neural parameters with 12 labels, but limits the model's learning capacity.

This particular fit is a **small exploratory parameter calibration**, not successful full architecture training. End-use benchmark remains the experimental interaction-response endpoint.

## Held-out 282-mutation evaluation, FOS alone

| Arm | Spearman (higher) | Top-5 precision | Top-10 precision | MAE (lower) |
|---|---:|---:|---:|---:|
| Frozen V49 alone | **0.955806** | **0.40** | **0.80** | 0.424007 |
| ESM-2 native unmasked logit margin (not response-calibrated) | 0.678473 | 0.20 | 0.20 | 5.338338 (unscaled) |
| V49 + calibration-only ridge on ESM-2 margin; 12 anchors | 0.951108 | 0.40 | 0.70 | **0.299542** |
| Internal V49+real-3D-GATv2+ESM-2, seed 7 | 0.944275 | 0.20 | 0.60 | 0.314834 |
| Internal model, seed 17 | 0.944275 | 0.20 | 0.60 | 0.314811 |
| Internal model, seed 27 | 0.944267 | 0.20 | 0.60 | 0.314847 |

Do not interpret the uncalibrated ESM-2 numerical MAE as a fair numeric-response comparison; its logit-margin units are different. Spearman is meaningful as a rank-only comparison of that zero-shot score.

### Exact internal-pathway ablations after fitting

Mean absolute mutation-response prediction change relative to the full fitted model, over the 282 withheld mutations:

| Seed | Remove V49 internal pathways | Shuffle edge-feature geometry registration |
|---|---:|---:|
| 7 | 0.00002307 | 0.000000745 |
| 17 | 0.00002104 | 0.000000752 |
| 27 | 0.00001881 | 0.000000746 |

The post-fit ablative models have essentially identical rank outcomes to the full model. The learned V49-internal gates also remained very close to zero (roughly 0.0008–0.0053) after 15 steps. **The measured performance is predominantly V49 plus ordinary scalar ESM-2 calibration; the new internal-conditioning architecture is not making a significant contribution.**

The edge-registration shuffle is a *feature-multiset-preserving control*, **not** a physically plausible re-docked pose. Conclusions are therefore restricted to learned sensitivity to the current graph features.

## Run and reproducibility

```bash
PYTHONPATH=src:. python benchmarks/jun_fos_realpose_internal_20261022/audit_structure_alignment.py --workbook /path/to/public/jun_data3.xlsx
PYTHONPATH=src:. python benchmarks/jun_fos_realpose_internal_20261022/evaluate_matched_fos_internal.py \
  --repo . --pdb benchmarks/jun_fos_realpose_internal_20261022/1fos.pdb \
  --workbook /path/to/public/jun_data3.xlsx \
  --out benchmarks/jun_fos_realpose_internal_20261022/jun_fos_internal_all3_ablation.json \
  --seeds 7 17 27 --steps 15
```

Requires numpy, torch, Biopython and official pretrained ESM-2 8M weights cached; the large public workbook is intentionally not committed. Historical adapter state and V49 code are already in this repo. Results contain provenance, method names, fold IDs, real structure coverage, input SHA256, seed diagnostics, masked-label leakage safeguards and evaluation scores.

## Decision / future experiment

This is a strong falsification of the claim that merely feeding V49 responses into this weakly trained 3D adapter improves ranking for FOS. It is **not** evidence that a richer geometry model cannot work. Improving the genuine original objective needs (a) more paired partners with reliable structures and mutation-response panels, (b) substantially more response-labeled training examples, and (c) new independent family-disjoint endpoint tests; do **not** optimize architecture repeatedly on this same one held-out FOS context.

The fully integrated code remains valuable as an executable prototype with correctly aligned experimental mutation identities, real 3-D graph input, and exact frozen V49 functionality. **No validated improvement, novelty, de novo generation success or binding/stability gain is claimed.**