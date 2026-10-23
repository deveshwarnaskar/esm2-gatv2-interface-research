# V58: real ESM-2 + internal GATv2 integration

Date: 2026-10-23. Branch: research/v58-interlayer-graph-utility-20261023. Parent V57: 983e31e.
**THIS VERSION INTERVENES AFTER ESM-2 LAYER 3, BEFORE LAYERS 4-6 AND THE ORIGINAL ESM-2 LANGUAGE-MODEL HEAD.**

## Implemented

- Frozen official ESM-2 8M t6, graph updates layer-3 binder representations prior to remaining transformer computation.
- Trainable single-head bipartite GATv2 (or matched mean control), 31-feature N/CA/C orientation-sensitive target-binder edges.
- Per-binder router using native vs shifted-target registration disagreement. Shifting target IDs is an artificial computational control, NOT a physically realistic alternative pose.
- Graph residual bounded to 12% of binder layer-3 RMS norm. Absent interface contacts give exact ESM-2 identity.
- Exactly 86,050 trained adapter parameters. No target-specific mutation-response experiments, DMS labels, binding assays, V49 panels or final-logit shortcut.
- Native masked interface residue CE + 0.25 KL to frozen ESM + 0.5 squared worsening penalty. ESM-2 frozen.
- For testing: official ESM forward-hook changes downstream predictions, graph+router gradients nonzero, hook removed correctly, empty-contact ESM identity.

## Train-only source-derived development protocol

Frozen prior source-derived PINDER development manifest:
222 train, 62 development examples, 47 recorded family labels; original project test/final holdout untouched. 15% frozen masked binder interface positions (no unmasked binder label leakage), seeds 7/11/23, 2 epochs each. Same masks and official ESM logits across all arms. Three GATv2 + three mean aggregation models trained, 6 checkpoints committed.

| Arm, three-seed mean | Per-complex masked NLL lower better | Top-1 accuracy |
| --- | --- | --- |
| Frozen ESM-2 | 2.686669 | 0.176882 |
| Layer-3 ESM-2 + GATv2 | 2.680965 | 0.175000 |
| Layer-3 ESM-2 + mean aggregation | 2.680853 | 0.175000 |

GATv2 versus ESM NLL = -0.005704 (0.21% relative). Descriptive family-bootstrap 95% interval: [-0.019394,+0.007178], includes zero.

GATv2 minus mean NLL = +0.000112 (mean was slightly better), interval [-0.000115,+0.000372], includes zero.

Top-1 difference GATv2 minus ESM = -0.001882 (slight degradation).
Native graph minus shuffled target-identity NLL = -0.000230, interval [-0.001094,+0.000724], includes zero.

**Gates failed.** Not a demonstrated attention-specific gain, affinity gain, native-pose advantage, independent design outcome or paper-ready validated novelty.

## Exact reproducibility on Windows/WSL

Worktree: D:\V58_Internal_GATv2_ESM2_20261023
Official fair-ESM 2.0.0 environment Python: /mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
Use PYTHONPATH=/mnt/d/V58_Internal_GATv2_ESM2_20261023/src.

Example commands:

  cd /mnt/d/V58_Internal_GATv2_ESM2_20261023
  export PYTHONPATH="$PWD/src"
  PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
  $PY -m unittest discover -s tests -p test_v58_real_interlayer.py -v
  $PY scripts/v58_train_internal.py --cache /mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt --out results/v58_gatv2_seed7.json --seed 7 --epochs 2 --attention gatv2
  $PY scripts/v58_summarize_internal.py --root results --out results/v58_summary.json

Repeat train for seeds 11/23 and mean control. Checkpoints are results/v58_gatv2_seed7.pt etc and are small trained graph adapters; official ESM-2 pretrained weights load separately.

## Real structure PDB/mmCIF inference CLI (COMPLETED and smoke-tested)

  $PY scripts/v58_predict_interface.py --complex-file examples/v58_training_example.pdb --target-chain A --binder-chain B --checkpoint results/v58_gatv2_seed7.pt --max-positions 5 --greedy-iterations 3 --out results/v58_refinement_smoke.json

The PDB input must have distinct target/binder chains in the same complex coordinate frame, with complete N/CA/C backbone and canonical residues. Contact cutoff is CA distance <=8 Angstrom. May accept conventional RFDiffusion/ProteinMPNN-style complex PDB outputs after they are prepared with a current binder sequence, but input translation from individual RFdiffusion files is not automatically handled.

The example PDB is mechanically converted from the historic PINDER TRAIN complex 2fyu, NOT a new validation set. End-to-end testing passed: 196-residue target, 75-residue binder, 18 contact edges, five masked predictions, optional three-position sequential fixed-backbone residue proposals and complete proposed binder sequence. Use --positions 16,21,22 for a custom 1-based binder interface subset.

This is a proposed sequence heuristic, **NOT measured affinity, stability, docking or demonstrated de novo binder success.** No experimental data needed to run inference.

## Possible novelty, not yet demonstrated

A candidate methodological hypothesis is **registration-contrast-informed, bounded per-residue GATv2 intervention directly within frozen ESM-2**. Plain structure adapters, ESM fusion, GATv2, utility gating and negative views already have prior art. Exact novelty and predictive contribution have not passed rigorous prior-art or ablation evaluation.

Important related works:
- LM-Design (Zheng et al., ICML 2023): https://proceedings.mlr.press/v202/zheng23a.html
- SPURS: https://www.nature.com/articles/s41467-025-67609-4
- Endowing protein language models with structural knowledge: https://academic.oup.com/bioinformatics/article/41/11/btaf582/8305579

Next scientifically necessary tests: strong external structural pretraining/adequately sized family-disjoint data, physicochemical interface/pose-controls, direct external pretrained structure-encoder baselines, and prospective unseen-family design or binding evidence. This development set has already informed model revisions and must not be called independent validation.

All earlier negative experiments PR5/PR6 and original sealed final holdout were preserved.
