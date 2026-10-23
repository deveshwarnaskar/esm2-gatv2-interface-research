# V59: reproduce LM-Design's architectural ideas and test against our ESM-2 + GATv2

Date 2026-10-23. Branch: research/v59-lmdesign-reference-20261023.
Parent V58: a451ed3. Original sealed final holdout/PR5/PR6 preserved.

## The actual paper and official repository

- Paper: Zaixiang Zheng et al., Structure-informed Language Models Are Protein Designers (ICML 2023), https://proceedings.mlr.press/v202/zheng23a.html
- **OFFICIAL implementation is BytedProtein/ByProt**, https://github.com/BytedProtein/ByProt , not Meta ESM examples/lm-design (which is a different paper).
- Official ByProt clone on Windows: D:\LMDesign_Official_Reference_20261023 , commit dd279dc85f76ee2c28c819b71bf3911b90159f0a.
- Read upstream: src/byprot/models/fixedbb/lm_design/esm2_adapter.py and modules/esm2_adapter.py.
- Actual LM-Design trains pretrained **ProteinMPNN-CMLM structure encoder**, passes its features as keys/values to **cross-attention plus bottleneck FFN in the LAST ESM-2 transformer**, then iteratively refines the predicted sequence, default 5 denoising steps.
- Official pretrained LM-Design ESM-2 650M checkpoint: https://zenodo.org/records/10046338/files/lm_design_esm2_650m.zip?download=1 . The published checkpoint is ~1.6 GB compressed. ByProt README describes training on an A100 and requires an old Python 3.7/Torch 1.12 stack. THIS WAS NOT EXECUTED on the limited local WSL host (3.6 GiB RAM, no exposed GPU). Do not imply we reproduced the authors' original reported sequence-recovery performance.

## What was ACTUALLY implemented and run

A **scaled-down LM-Design-inspired architecture** with:
1. Official *pretrained* **CA-only ProteinMPNN v_48_020** weight file from locally obtained public ProteinMPNN source, hash SHA256 f28f40170e21858c5ff31ef50b6e63414ff76dc331b19f85aa8586a12031744a, 48-neighbor pretrained structural encoder, 128-channel output. The structural embeddings contain **no sequence residue labels**, so mask labels do not leak through them.
2. **Official frozen ESM-2 8M** sequence model, 6 transformer layers; lightweight trained multihead structural **cross-attention + bottleneck FFN at its last layer**, before original LM head, scaled from the official architecture.
3. Matched **+GATv2** arm: additionally train a target–binder oriented 31-edge-feature GATv2 interface branch to affect the query and hidden fusion of the pretrained structural adapter. Structural branch only does not use GATv2.
4. Both arms include a bounded per-residue hidden residual, fixed cap 15% relative norm, plus native masked residue NLL + 0.2 KL to frozen ESM + 0.3 harm penalty. This cap and penalty are OUR modifications, not official LM-Design.
5. **Five-pass denoising-like iterative refinement**, conditioning on previously proposed residues, while holding the nondesignated binder sequence fixed. This is a bounded *approximation of the decoding motif*, NOT exact upstream ProteinMPNN-CMLM initialization or a faithful replication of the paper.
6. Original frozen ESM-2 8M and official CA-ProteinMPNN are not redistributed. Official ByProt code was inspected as a locally separate reference; the new implementation files are independently written and credited.

**Thus these are two honest, labeled controls: LM-Design-inspired pretrained-structure baseline and that same baseline plus GATv2. Neither is the original LM-Design 650M model.**

## Measured matched training-source development results

Pre-existing **222 TRAIN-derived training / 62 TRAIN-derived development** PINDER complexes, 47 development family labels, source manifest digest 59eed864168e2c571f23dc5311ee1e79b2e6d6b208b489406b328f03600e3272, frozen 15% interface masks, seeds 7/11/23, two fixed epochs, AdamW LR 0.0005.

| Method | Dev masked-residue macro NLL (lower) | Dev top-1 (higher) |
| --- | ---: | ---: |
| Frozen ESM-2 8M | **2.686669** | **17.688%** |
| V58 internal GATv2, earlier 3-seed control | 2.680965 | 17.500% |
| **V59 LM-Design-inspired structural adapter (3 seeds)** | **2.674855** | 15.865% |
| V59 structural adapter + GATv2 (3 seeds) | 2.676794 | 16.492% |

The LM-inspired adapter reduces NLL **0.011814** (0.44%) relative to ESM-2, descriptive family bootstrap 95% interval [-0.045302,+0.022430], crosses zero. Adding GATv2 to LM-style structural adapter **increases NLL by 0.001940**, family CI [-0.001962,+0.005686], crosses zero. Top-1 recovery of both LM-style arms is *worse* than ESM-2. No independent structural-mechanism-specific benefit or de novo binding advantage is shown.

**Decision: reference reproduction exercise COMPLETED; positive new architectural/paper gate FAILED.** Simply copying some successful LM-Design features at 8M scale and small source-derived development data does not reproduce the paper's external 650M benchmark performance.

## How to rerun the REAL code on this PC

Worktree: D:\V59_LMDesign_Reference_20261023
Environment (WSL, fair-esm 2.0.0 + PyTorch):
/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python

From WSL:

  cd /mnt/d/V59_LMDesign_Reference_20261023
  export PYTHONPATH="$PWD/src"
  PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
  $PY -m unittest discover -s tests -p test_v59_lmdesign_reference.py -v

Train on existing source-only masked ESM and pretrained CA structural caches:

  $PY scripts/v59_train_lmdesign_scale.py --esm-cache /mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt --structure-cache results/v59_pretrained_ca_features.pt --arm lm_only --seed 7 --epochs 2 --out results/v59_lm_only_seed7.json
  $PY scripts/v59_train_lmdesign_scale.py --esm-cache /mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt --structure-cache results/v59_pretrained_ca_features.pt --arm lm_gatv2 --seed 7 --epochs 2 --out results/v59_lm_gatv2_seed7.json

Repeat seeds 11 and 23. Summarize:

  $PY scripts/v59_summarize_reference.py --root results --out results/v59_summary.json

Actual structure input inference/iterative refinement, tested on historical TRAIN complex:

  $PY scripts/v59_predict_lmdesign_scale.py --pdb examples/v58_training_example.pdb --target-chain A --binder-chain B --checkpoint results/v59_lm_gatv2_seed11.pt --max-positions 5 --iterations 5 --out results/v59_5step_refinement_smoke.json

Outputs selected 5 interface positions, original full binder sequence, new proposed full binder sequence, 5-step trace. One end-to-end real historical TRAIN-complex smoke passed. It is **NOT experimental binding validation**, and is not a blind de novo sequence-design benchmark. Do not imply any proposed mutation improves affinity.

## Research and novelty implications

- Pretrained structural signal appears more useful for small-data NLL than our pure scratch-trained GATv2, but that observation is not statistically robust and does not transfer to top-1 recovery.
- Strong cross-attention and structural encoder pretraining are **prior art from LM-Design** and cannot be claimed as original.
- Residue-wise confidence routing, graph adapters, negative registration and residual norms have prior art. A precise novel mechanism needs a new, independently tested hypothesis, not just a rearrangement.
- For credible external evidence, run the *official 650M pretrained LM-Design on a GPU-equipped environment with its own original tasks* to establish exact reproduction, then compare all methods on the same family-disjoint interface benchmark and direct de novo functional readout. The result here does not support a publishable improvement claim.
- Original final holdout untouched; PR5/PR6 and negative V49-V58 results preserved.

