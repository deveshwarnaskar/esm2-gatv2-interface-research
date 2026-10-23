# V59: Completed LM-Design-style Structural-Key GATv2 + ESM-2 Research Model

Date: October 23, 2026. Branch: research/v59-lmdesign-reference-20261023. Parent V58 a451ed3.

**Working implementation and trained inference: YES. Official LM-Design 650M reproduction: NO. Publishable improvement demonstrated: NO.**

## Verified Official Research Reference

Source: https://github.com/BytedProtein/ByProt
Cloned in D:\LMDesign_Official_Reference_20261023 at commit dd279dc85f76ee2c28c819b71bf3911b90159f0a.

Official architecture, read from source files:
- src/byprot/models/fixedbb/lm_design/esm2_adapter.py
- src/byprot/models/fixedbb/lm_design/modules/esm2_adapter.py
The original LM-Design combines a ProteinMPNN-CMLM structural encoder, an ESM-2 650M language model, structural cross-attention and a bottleneck FFN inside a transformer block, and iterative sequence denoising, trained using large structure datasets.

## Implemented, fully trained small CPU model

1. Load official pretrained CA-only ProteinMPNN v_48_020 weights; checkpoint SHA256 f28f40170e21858c5ff31ef50b6e63414ff76dc331b19f85aa8586a12031744a. Encode target and binder 3D backbone positions into **128-dimensional sequence-free structural features**. This is the original ProteinMPNN encoder, NOT the exact LM-Design CMLM structural encoder.
2. Load official frozen ESM-2 8M. Use the last transformer layer's intermediate representations and the original pretrained LM head. This CPU-feasible backbone is NOT LM-Design 650M.
3. Add trainable multihead cross-attention from ESM binder states to pretrained binder structural node keys/values. Follow with a bottleneck FFN, inserted before original language-model logits. All computed on real ESM representations.
4. Define four matched controls:
   - lm_only: cross-attention plus FFN (LM-Design-inspired scaled reference)
   - lm_gatv2: GATv2 perturbs the ESM query before structural cross-attention
   - lm_struct_gatv2: **GATv2 updates the pretrained ProteinMPNN structural KEY and VALUE representations** using a target-binder 31-feature oriented interface graph, then cross-attention integrates those features into ESM.
   - lm_struct_mean: otherwise identical to lm_struct_gatv2 except mean aggregation replaces graph attention. This tests GATv2-specific attention.
5. Train 12 completed models: four arms x seeds 7,11,23, two fixed epochs, AdamW LR 0.0005, frozen ESM-2 and frozen CA-ProteinMPNN; 222 source-train complexes and 62 source-derived development complexes. 15% masked binder interface residues (labels never fed to the frozen binder ESM forward at masked positions). No experiment-response/V49 panels.
6. Limited relative hidden change 15% RMS norm; native masked-residue NLL loss plus 0.2 KL anchor to frozen ESM plus 0.3 squared harm penalty.

## Honest Real Development Results

Same source-derived historical PINDER 222 train, 62 development (47 family labels), three seeds. Macro NLL lower is better and top-1 masked native-residue reconstruction higher is better:

Model                                  | NLL      | Top-1
Frozen official ESM-2 8M               | 2.686669 | 17.6882%
LM-Design-style cross-attention        | 2.674855 | 15.8647%
LM-Design-style plus ESM-query GATv2   | 2.676794 | 16.4919%
LM-Design-style plus structural GATv2  | 2.673597 | 18.3289%
LM-Design-style plus structural mean   | 2.673754 | 18.3289%

Structural-key GATv2 versus frozen ESM-2: -0.013072 NLL (0.49% relative), and +0.64 percentage points top-1. These are positive descriptive point estimates.
HOWEVER family-cluster bootstrap 95% NLL difference [-0.04448,+0.02121] includes 0, not established. Top-1 difference CI [-0.0341,+0.0569] includes 0.
Structural-key GATv2 versus LM-only: -0.001257 NLL (CI [-0.00651,+0.00413]) includes zero.
Structural-key GATv2 versus matched structural mean: -0.000156 NLL (CI [-0.000505,+0.000231]) includes zero; same top-1.

This cohort was reused in many prior V5x experiments. Neither p-values nor confidence intervals from this source-derived development set prove independent generalization. None of the predeclared development improvement gates passes (>=1% NLL and GATv2-specific validated advantage). No independent mutation, affinity, stability or de novo binding result is established.

## Working structure-to-proposed-sequence inference

Executable: scripts/v59_predict_lmdesign_gatv2.py
Input: a valid bound complex PDB or mmCIF, target and binder chain IDs with complete N/CA/C coordinates in one reference frame.
Loads official pretrained CA-ProteinMPNN locally, official ESM-2 8M, trained LM-Design-style cross-attention and structural-key GATv2 head.
Selects interface residues (default five), computes probability profiles, then performs up to five iterations of native-backbone residue proposals. Outputs a JSON with complete candidate binder sequence, proposed changes and iteration trace.

Successfully smoke-tested on one historical TRAIN-only converted PINDER complex (target 196 aa, binder 75 aa, 18 inter-chain CA contact edges); predictions and candidate sequence exported. This does not prove improved binding. The original PINDER test and final holdout remain sealed.

## Reproduce on user's Windows WSL

Local branch: D:\V59_LMDesign_Reference_20261023
Existing Python: /mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python

cd /mnt/d/V59_LMDesign_Reference_20261023
export PYTHONPATH="$PWD/src"
PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python

$PY -m unittest discover -s tests -p test_v59_lmdesign_reference.py -v
$PY scripts/v59_predict_lmdesign_gatv2.py --complex-file examples/v58_training_example.pdb --target-chain A --binder-chain B --checkpoint results/v59_lm_struct_gatv2_seed7.pt --iterations 5 --max-positions 5 --out results/v59_end_to_end_smoke.json

To rerun matched training:
$PY scripts/v59_train_lmdesign_scale.py --esm-cache /mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt --structure-cache results/v59_pretrained_ca_features.pt --arm lm_struct_gatv2 --seed 7 --epochs 2 --out results/v59_lm_struct_gatv2_seed7.json

The 39 MB derived MPNN structural cache is kept locally, excluded from Git for size, and reproducible using:
$PY scripts/v59_cache_pretrained_structure.py --manifest /mnt/d/ESM2_GATv2_Trained_Audit_20261022/results/oriented_gatv2_qualified_source_manifest_20261022.json --esm-cache /mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt --out results/v59_pretrained_ca_features.pt

Files:
src/interface_esm/v59_lmdesign_adapter.py — model implementation.
scripts/v59_train_lmdesign_scale.py — four-arm source-only trainer.
scripts/v59_compare_three_arms.py — four-arm paired/family bootstrap summary (file name retained).
scripts/v59_predict_lmdesign_gatv2.py — PDB/mmCIF iterative inference CLI.
tests/test_v59_lmdesign_reference.py — 5 passing real-official ESM + GATv2 tests.
results/v59_four_arm_summary.json — 12-run score comparison and all families.
results/v59_*_seed*.pt and corresponding JSON — 12 real trained model checkpoint and evaluation records.
results/v59_end_to_end_smoke.json — inference end-to-end observed output.

## Candidate technical distinctiveness / boundary

Hypothesis: inter-chain oriented target-interface GATv2 ON PRETRAINED STRUCTURAL KEYS AND VALUES feeding a small frozen-ESM transformer cross-attention structural adapter. Prior-art overlap with LM-Design, structure-informed PLM, protein geometric adapters and GATv2 is substantial. A definitive novel mechanism is NOT established. Experimental superiority of GATv2 attention over matched mean aggregation was NOT demonstrated, and independent binding or design evaluation remains necessary.

The original PR5/PR6 negative checkpoints, V49–V58 results and protected final holdout are preserved.
