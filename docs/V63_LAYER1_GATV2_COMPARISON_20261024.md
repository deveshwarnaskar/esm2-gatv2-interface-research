# V63: Why layer 1? Real ESM-2 8M GATv2 after-layer-1 versus after-layer-3 audit

2026-10-24. Worktree D:\V63_Layer1_GATv2_20261024.
Branch research/v63-layer1-gatv2-injection-20261024. Parent V62 9bf87ba.
No final holdout accessed, no changes to V61/V62 branches/negatives.

## Architecture: ESM-2 does NOT predict its final amino acid at layer 3

Official \`esm2_t6_8M_UR50D\`: 6 stacked transformer blocks, followed by normalization and pretrained LM prediction head. In our existing implementation \`src/interface_esm/v59_lmdesign_adapter.py\`, we register a forward hook on \`backbone.layers[after_layer-1]\`. This hook takes the **intermediate binder hidden vectors** after a transformer block, combines them with **original pretrained ProteinMPNN-CMLM structural features modified by target–binder GATv2**, then passes the updated vectors through the *remaining ESM-2 blocks*, normalization and original LM head.

- V61: graph injected **after layer 6**, before the prediction head; ESM's language layers do not subsequently process the update.
- V62: graph injected **after layer 3**, so ESM layers 4,5,6 process it.
- **V63: graph injected after layer 1**, so ESM layers 2,3,4,5,6 process it.

After layer 1 is still *after* the first ESM block; graph-injection before the first ESM block is a separate architecture requiring a pre-hook or embedding intervention. There is NO initial amino-acid output before GATv2 in any of these three branches. CMLM supplies the initial proposed binder sequence, which ESM receives as context. The ESM-2 final amino-acid logits are calculated after all six blocks.

This test answers the user's exact "why not layer 1" objection instead of assuming layer 3 is optimal.

## Matched completed training

New isolated V63 branch. No overwrite of any other agent's work. Reused historical PINDER TRAIN-derived source split: 222 train, 62 development (6,409 binder positions), 47 recorded family labels. Same original pretrained frozen ByProt ProteinMPNN-CMLM and ESM-2 8M, five-pass complete-binder refinement, 8 Å contact graph, 3x weighted interface positions in training objective, four epochs, AdamW LR 0.0005, initial ESM correction gate bias -1.5, fixed seeds 7,11. Compared:
1. ESM-2 8M + CMLM structural GATv2 inside ESM after layer 1.
2. Exact same architecture but ordinary neighbor mean aggregation.
3. Same with no explicit graph.
The previously completed V62 runs for these three arms/seed settings after layer 3 are the matched comparators.

**6 newly trained V63 models, 6 existing V62 comparators.**
New source: \`scripts/v62_train_interface_gate.py\` extended to accept \`--inject-after-layer 1\` (without changing original graph or any other hyperparameters).
Results: \`results/v63_layer1_{gatv2,mean,only}_seed{7,11}.{json,pt}\`.
Audit: \`scripts/v63_compare_layer1_vs3.py\`, \`results/v63_layer1_vs3_summary.json\`.

## Mean native sequence recovery (two fixed seeds, macro per complex)

| Architecture | Entire binder native AA recovery | Contact/interface native AA recovery |
|---|---:|---:|
| Original official pretrained CMLM only | 36.0511% | 42.6174% |
| **GATv2 after ESM layer 1** | **36.1481%** | **42.3303%** |
| Mean pooling after ESM layer 1 | 36.1578% | 42.4916% |
| No graph, adapter after ESM layer 1 | 36.1141% | 42.3484% |
| **GATv2 after ESM layer 3** | **36.1634%** | **42.6236%** |
| Mean pooling after ESM layer 3 | 36.1634% | 42.6236% |
| No graph, adapter after ESM layer 3 | 36.1789% | 42.5988% |

For GATv2, **layer-1 minus layer-3 full recovery = -0.01526 percentage points**, and interface recovery = **-0.29329 percentage points**. A descriptive 95% family-cluster bootstrap interval on the full recovery difference spans **[-0.10607,+0.07001] percentage points**, so the small difference cannot establish one insertion layer's true superiority. GATv2 after layer 1 still did **not** beat same-place mean aggregation: -0.00972 percentage points whole-binder; -0.16129 percentage points on contact residues. With layer 3, GATv2 and mean tie for native amino-acid top-choice recovery on this cohort.

These figures are **native sequence reconstruction**, not protein binding/affinity, docking, stability, or off-target specificity. CMLM's original complete sequence is the proposal at time zero; final refinement predicts the full binder sequence. Known binder residue labels are used for training/evaluation only, never input to the sequence generators.

**The same source-derived 62-complex development cohort has repeatedly guided prior variants. This V63 comparison is a useful engineering test, NOT an independent publishable benchmark, and no original sealed holdout was opened.** Changing insertion position cannot by itself force GATv2 to learn target-conditioned corrections that pretrained CMLM does not already know.

## Working inference and verification

Real official ByProt \`examples/3uat.pdb\` with target chain A (276 aa) and binder chain B (14 aa), 8 Å contact graph: layer 1 trained GATv2 checkpoint ran all 5 passes and completed a full-length binder sequence. Diagnostic proposal unchanged from strong initial CMLM for this example; no experimental binding claim.

\`\`\`bash
cd /mnt/d/V63_Layer1_GATv2_20261024
export PYTHONPATH="$PWD/src:$PWD/scripts"
PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
$PY -m unittest discover -s tests -p test_v63_layer1.py -v
$PY scripts/v62_predict_pdb_full_sequence.py \
    --pdb /mnt/d/LMDesign_Official_Reference_20261023/examples/3uat.pdb \
    --target-chain A --binder-chain B \
    --checkpoint results/v63_layer1_gatv2_seed7.pt \
    --graph-cutoff 8 --iterations 5 \
    --out results/v63_layer1_demo.json
\`\`\`

Four tests pass: learned graph query/value and gate receive nonzero gradients from the native sequence objective, a real hook acts after ESM layer 1 without leaking or persisting into later backbone runs, same cohort and 6 trained checkpoints verified, real PDB inference metadata verifies layer1 and full-binder output. The original ESM forward logits return exactly unchanged after hook cleanup.

## Scientific decision

**Layer 1 is valid and now implemented. However, it did not improve prediction relative to layer 3 under this matched comparison, nor make GATv2 better than mean aggregation.** Earlier injection is not inherently better. A more fundamental issue is target-contact-specific supervision and the small influence of the learned GATv2 branch, as V62 demonstrated (cyclic target-node misregistration changes no top-choice predictions across 6,409 positions). The next meaningful research stage is train-only target-conditioned evidence and family-disjoint evaluation, not another ungrounded claim that layer depth alone fixes the model.
