# V61 — Original ProteinMPNN-CMLM + ESM-2 8M + GATv2 with complete-sequence five-pass refinement

2026-10-23. Branch: research/v61-cmlm-esm8m-iterative-sequence-20261023.
Parent: V60 c2aa936. Original held-out test and final sealed holdout were NOT opened.

## Why we changed the previous approach

The original LM-Design uses **pretrained ProteinMPNN-CMLM**, not just CA-only ProteinMPNN. Our earlier V59 used the latter, which learns structural patterns using only alpha-carbon (CA) positions and has a different learned output architecture. The actual ByProt ProteinMPNN-CMLM uses four backbone atom coordinates **N, CA, C, O** and includes a trained **masked/non-autoregressive sequence decoder**, so it can directly generate a plausible initial sequence from backbone geometry. The decoder is essential: it is not interchangeable with structural encoder features.

LM-Design also refines **complete sequences** iteratively instead of predicting just 5 binder contact residues. V59's synthetic five-position update was therefore NOT a faithful LM-Design-like inverse folding loop.

A large GPU is NOT required for the original ProteinMPNN-CMLM encoder and decoder or ESM-2 8M. A GPU was only a practical requirement for the **original 650M** checkpoint reproduction under the user's current 8 GB RAM Intel-only machine.

## What was actually implemented and run

1. Downloaded **568 genuine original PINDER 2024-02 PDB source files**, covering all 222 training + 62 source-derived development target/binder complexes. For all 284 complexes, matched every sequence and original N/CA/C coordinate and recovered genuine backbone oxygen O coordinates. **Zero failed alignments and zero invented oxygen atoms.** The PDB downloads and derived cache remain local, outside Git.
2. Loaded the actual **original official ByProt ProteinMPNN-CMLM** checkpoint from Zenodo. Strict pretrained encoder and decoder weight loading; trained weights frozen.
3. Ran that pretrained CMLM over complete target+candidate binder geometry, target sequence visible but **every binder amino acid unknown** to the CMLM. Saved its full binder sequence and full 20-AA logits for all 284 complexes.
4. Compared its native binder sequence recovery on all 62 source-derived development complexes: **36.0511% correct** on a per-complex macro average before any ESM2/GATv2 refinement.
5. Trained original official frozen ESM-2 **8M** + learned in-transformer structure cross-attention/bottleneck adapter using **original CMLM structural features** and full-sequence native reconstruction labels. Input sequence is the pretrained CMLM proposal, optionally 30%, 60%, 85% of proposal masked. **No native binder identities are fed in as tokens**; native labels are used only as targets in the loss.
6. Compared three matched arms: structural adapter alone, same adapter + inter-chain oriented GATv2 on original pretrained CMLM structural keys/values, and same adapter + mean neighbor aggregation. Matched seeds 7,11,23; two fixed training epochs each = **9 fitted checkpoints**.
7. Added a learned **conservative probability mixer** between original pretrained CMLM predictions and ESM2/graph predictions. A low initial correction weight prevents discarding strong CMLM scores before a correction is learned. Native sequence loss, squared degradation penalty and gate-size regularizer are trained.
8. Implemented **five-step full-binder mask-predict**: start with CMLM's entire proposed binder sequence, run ESM-2 + optional GATv2, propose an entire sequence, mask a decreasing number of lowest-confidence positions (80%, 60%, 40%, 20% approximately), predict again, and finish with a complete sequence. All binder positions are considered, not just the interface. This is a scaled LM-Design-inspired decoder, **not the authors' exact 650M refinement implementation**.

A separately evaluated initial V61 model that **started from an entirely blank binder** recovered only 7.57% and degraded from 7.83% after refinement. This negative result is preserved as \`results/v61_cmlm_gatv2_seed7.json\`. Using the original CMLM sequence initialization was the consequential correction.

## Actual matched full-binder development results

All scores below are **native full-binder sequence recovery**, so a 36% figure means around 36 of every 100 native binder residues were predicted correctly. This is **NOT** binding success rate, measured affinity, docking accuracy or de novo binder validation.

222 train / 62 development complexes, **6,409 development binder residues**, 3 fixed seeds, 5 complete-sequence prediction passes:

| Model | Three-seed per-complex mean native full-binder recovery |
|---|---:|
| Official pretrained original CMLM initial sequence (no ESM2) | 36.0511% |
| CMLM + frozen ESM2 8M + structural attention, no graph | **36.1442%** |
| CMLM + frozen ESM2 8M + structural-key **GATv2** | 36.1369% |
| CMLM + ESM2 8M + structural-key **mean aggregation** | 36.1369% |

- GATv2 vs original CMLM: **+0.0858 percentage points**, family-cluster *descriptive* 95% interval **[-0.0566,+0.2381] percentage points**. Includes no improvement.
- GATv2 vs mean aggregation: **exactly 0.0000 percentage-point difference on this dataset across the three seeds**.
- GATv2 vs no graph: **-0.0073 percentage points**, no evidence graph attention added value.
- The gate gave ESM2/graph ~4–5% mean weight, so the resulting prediction is dominated by pretrained CMLM, as expected on this small training set.
- These 62 development complexes have already been used repeatedly to guide V5x changes. They are **not an independent external test**. Statistical intervals here are descriptive and cannot establish publication-grade generalization.

**Result: complete 8M+CMLM+GATv2 architecture, training, true five-pass complete sequence inference working; GATv2-specific accuracy improvement not demonstrated.** The useful improvement was replacing the much weaker blank-sequence initialization with the original pretrained CMLM decoder. Do not claim novel/better binder design or published LM-Design 650M performance replicated.

## Run the actual trained model on an input PDB

Worktree: \`D:\V61_CMLM_ESM8M_FullSequence_20261023\`
WSL environment: \`/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python\`

\`\`\`bash
cd /mnt/d/V61_CMLM_ESM8M_FullSequence_20261023
export PYTHONPATH="$PWD/src:$PWD/scripts"
PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
$PY scripts/v61_predict_pdb_full_sequence.py \
  --pdb /mnt/d/LMDesign_Official_Reference_20261023/examples/3uat.pdb \
  --target-chain A --binder-chain B \
  --checkpoint results/v61_anchored_cmlm_gatv2_seed7.pt \
  --iterations 5 --compare-native \
  --out results/v61_pdb_inference_smoke.json
\`\`\`

End-to-end test **PASSED on an upstream ByProt PDB**, distinct from the current PINDER development cohort: 276-residue target chain A, 14-residue binder chain B, 22 registered target-binder CA contact edges, complete five-pass output. Pretrained CMLM initial sequence and final sequence were both \`KNKIKNLKLLAQAP\`; no mutations proposed on that example. The function can intentionally keep a good CMLM sequence. The available native input sequence is read only to optionally report diagnostic accuracy under \`--compare-native\`, NOT given to either sequence generator. **This is a smoke test, not measured affinity or independently confirmed design performance**.

Requirements: valid PDB or mmCIF with complete N/CA/C/O atoms on both chains in one coordinate frame; frozen pretrained official ESM2 8M weights and original ByProt CMLM encoder+decoder (installed under V60 and original ByProt clone). Input target-binder backbone can originate from a structural design workflow, but a generated backbone is not itself evidence of genuine binding.

## Reproducibility data and source

- \`scripts/v61_build_4atom_cache.py\`: downloads original PINDER holo PDBs and verifies all four atoms, aligned with the historic source manifest; 284/284 exact matches.
- \`scripts/v61_cache_original_cmlm.py\`: caches original pretrained CMLM structure representations, 222+62.
- \`scripts/v61_pretrained_cmlm_initializer.py\`: caches whole-binder original pretrained CMLM sequence proposals and residue logits without any binder amino acid input.
- \`src/interface_esm/v61_cmlm_fusion.py\`: ESM2 8M plus CMLM structural adapter, GATv2, conservative probability gate and five-pass complete-binder refinement.
- \`scripts/v61_train_cmlm_fusion.py\`: complete-sequence training, 9 matched runs; adapters and gates learned, pretrained CMLM/ESM2 frozen.
- \`scripts/v61_compare_full_sequence.py\` and \`results/v61_nine_run_summary.json\`: nine-run paired summary and descriptive family confidence intervals.
- \`scripts/v61_predict_pdb_full_sequence.py\`: PDB/mmCIF structure-to-full-binder sequence CLI; end-to-end tested.
- \`tests/test_v61_full_sequence.py\`: 5 passing unit tests including no native binder input leakage and all nine compact checkpoint integrity checks.
- \`results/v61_anchored_*_seed*.pt\`: 9 compact trained adapters (1.6–1.9 MB each), **not** the separately installed pretrained ESM2 or CMLM weights.
- \`results/v61_anchored_*_seed*.json\`: nine per-complex fixed-seed results, kept with the negatives.
- \`results/v61_cmlm_gatv2_seed7.json\`: uncompetitive blank-start negative result, preserved.

Regenerate local (noncommitted) data cache from source:

\`\`\`bash
ROOT=/mnt/d/V61_CMLM_ESM8M_FullSequence_20261023
MANIFEST=/mnt/d/ESM2_GATv2_Trained_Audit_20261022/results/oriented_gatv2_qualified_source_manifest_20261022.json
ESM_CACHE=/mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt
$PY scripts/v61_build_4atom_cache.py --manifest "$MANIFEST" --cache-dir "$ROOT/external/pinder_pdbs" --out "$ROOT/results/v61_four_atom_aligned.pt"
$PY scripts/v61_cache_original_cmlm.py --four-atom-cache "$ROOT/results/v61_four_atom_aligned.pt" --esm-cache "$ESM_CACHE" --out "$ROOT/results/v61_original_cmlm_embeddings.pt"
$PY scripts/v61_pretrained_cmlm_initializer.py --manifest "$MANIFEST" --fouratom-cache "$ROOT/results/v61_four_atom_aligned.pt" --esm-cache "$ESM_CACHE" --out "$ROOT/results/v61_original_cmlm_initial_logits.pt"
$PY scripts/v61_train_cmlm_fusion.py --esm-cache "$ESM_CACHE" --cmlm-features "$ROOT/results/v61_original_cmlm_embeddings.pt" --cmlm-initial "$ROOT/results/v61_original_cmlm_initial_logits.pt" --arm cmlm_gatv2 --seed 7 --epochs 2 --out "$ROOT/results/v61_anchored_cmlm_gatv2_seed7.json"
\`\`\`

A complete rerun should choose new artifact paths or remove local existing caches deliberately; cache builders deliberately do not silently overwrite derived source artifacts.

## Scientific next goal

The **original pretrained CMLM decoder** should be treated as a serious baseline. Strongly improve this only with a published-data-scale training regime, actual interface-aware recovery objective, independent structure-family and homology-separated benchmark, and matched ablation in which GATv2's learned attention demonstrably improves over mean pooling. Investigate why the learned gate stays near 4–5% and why a two-epoch 222-complex adapter learns no robust additional sequence correction before proposing any publishable mechanism. Nothing in this checkpoint establishes biological binding affinity, stability, off-target safety or experimental de novo binder success.

Reference LM-Design authors: https://github.com/BytedProtein/ByProt
Publication: https://proceedings.mlr.press/v202/zheng23a.html
Original pretrained CMLM weights: https://zenodo.org/records/10046338
Previous V59/V60 and all negative results retained; original final holdout stays sealed.
