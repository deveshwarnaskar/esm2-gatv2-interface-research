# V62: CMLM/ESM-2 8M/GATv2 mixing and graph audit — October 24, 2026

Branch: research/v62-fusion-gat-gate-audit-20261024. Parent V61 df32a03.
**Implemented and evaluated, but GATv2 advantage not demonstrated.** Do not open the original final holdout. Data: 222 historical source-training complexes; 62 repeatedly used source-development complexes; 6,409 binder positions. Five-pass full-sequence decoding.

## What we corrected and what we actually measured

Published ByProt developed and pretrained its ProteinMPNN-CMLM non-autoregressive structural sequence decoder; its original checkpoint is already available. V61 correctly uses both this official CMLM encoder+decoder and frozen ESM-2 8M. The original CMLM alone recovers 36.0511% of native binder residues on this development cohort. V59 had used only another CA-only structural encoder, so CA-only versus CMLM figures were never an equivalent, controlled decoder comparison.

V61's GATv2 + cross-attention were hooked **after ESM-2 transformer layer 6, before the LM head**. That is before final amino-acid logits, but not early. V62 implemented **after transformer layer 3**, allowing ESM layers 4–6 to process the graph-modified hidden states. Nonzero gradients through trained graph attention verified.

## Gate sweep on existing V61 GATv2, seed7, five-pass decoding

| Inference gate offset | Mean ESM correction share | Full native binder recovery | Interface native recovery |
|---|---:|---:|---:|
| Original | 3.9% | 36.1480% | 42.6663% |
| +2 | 23.0% | **36.4538%** | **42.9916%** |
| +4 | 67.4% | 24.7122% | 31.6899% |
| +6 | 93.6% | 10.1698% | 10.9799% |

**Development-diagnostic ONLY:** choice of +2 was examined on the same previously reused development cohort; it is not independent validation. No-graph adapter with +2 attained 36.4290%, so this does not establish graph-specific benefit.

First-pass 6,409-position diagnostic: pretrained CMLM correct but ESM wrong at 72 positions, whereas ESM correct but CMLM wrong at only 34; both correct at 2,299, both wrong at 4,004. On interface positions these two disagreement classes were 6 and 5. This explains why fitting a gate on native training outcomes tends to reduce its influence: the new component frequently makes incorrect substitutions.

## Changed training (12 actual fitted checkpoints)

V62 starts mixing gate bias at -1.5 rather than -4; gives interface positions 3x native NLL weight; reduces penalty on large gate and on CMLM degradation; trains four epochs on source-only 222. Three matched arms: target-contact GATv2, simple graph mean, no graph. Frozen official pretrained CMLM and ESM-2 8M. No original test access.

| Matched experimental scheme | GATv2 full recovery | Mean graph | No graph |
|---|---:|---:|---:|
| Injection after ESM layer 6, 8 Å contacts, seed 7 | 36.1030% | 36.1488% | **36.1731%** |
| **Injection after layer 3, 8 Å, seeds 7 + 11** | 36.1634% | 36.1634% | **36.1789%** |
| Injection after layer 3, widened 12 Å graph, seed 7 | 36.1808% | 36.1808% | 36.1808% |

Early-layer 8 Å GATv2 on interface positions: 42.6236%; mean graph 42.6236%; no graph 42.5988%. The tiny difference is not confirmed and GATv2 makes exactly the same native full-sequence top-choice calls as matched mean aggregation for these runs. Overall no-graph slightly wins. Retrained gate reduces its own share to roughly 8–9%.

### Geometry and target dependence

8 Å development graph: of 6,409 binder residues, 5,395 have no target neighbor, 379 have one, 635 have two or more. On a one-neighbor node, GATv2 softmax attention equals mean averaging exactly. The 12 Å graph increases nodes with 2+ target neighbors from **635 to 2,196**; there was still no graph-specific full recovery advantage.

Target node misregistration audit on actual trained early-layer 8 Å GATv2 seed7: permuting target structural-node representations while keeping contact edges fixed changed **zero** of 6,409 binder amino-acid top-1 predictions, including zero of 1,014 interface positions. Mean per-class probability change ~1.72e-5. This is NOT a physical wrong-pose control; it is a computational sensitivity test. GATv2 parameters do receive nonzero gradients, but their influence on final outputs is tiny. See graph gate, gradients and norms in results/v62_graph_gradient_degree.json.

## Code, artifacts and reproduction

- scripts/v62_diagnose_gate.py — CMLM-vs-ESM disagreement table; fixed mixing and five-pass gate-bias sweeps.
- scripts/v62_train_interface_gate.py — new matched interface-weighted objective, gate initialization, and ESM layer 3 vs 6.
- scripts/v62_graph_cutoff_cache.py — genuine 8/12 Å N/CA/C oriented target–binder contact graphs from previously verified PINDER structures.
- scripts/v62_target_sensitivity.py — cyclic target-node misregistration diagnostic.
- scripts/v62_graph_diagnostics.py — graph-degree distribution, gradient magnitude and intervention cap.
- scripts/v62_summarize.py — 12 trained-run metrics, paired family descriptive intervals.
- results/v62_summary.json — audit summary, full point estimates and comparisons.
- results/v62_*_seed*.json and .pt — 12 trained models and source-development per-complex outcomes.
- scripts/v62_checkpoint_metadata.py — verified architecture configuration and preserved all tensor values while adding ESM insertion-layer and graph-cutoff metadata.
- scripts/v62_predict_pdb_full_sequence.py — full PDB/mmCIF target+binder N/CA/C/O -> original CMLM + ESM2 8M + trained graph + five-pass complete binder proposal. Checks checkpoint 8/12 Å and layer 3/6.
- tests/test_v62_gate_graph_audit.py — 5 passing regression tests.

Both 8 Å and 12 Å mid-layer GATv2 checkpoints ran the official ByProt 3uat.pdb end-to-end without changing its original CMLM proposal. These are functional CPU inference smoke tests, NOT experimental binder-affinity validation.

WSL execution:

    cd /mnt/d/V62_FusionGate_CausalAudit_20261024
    export PYTHONPATH="$PWD/src:$PWD/scripts"
    PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
    $PY -m unittest discover -s tests -p test_v62_gate_graph_audit.py -v
    $PY scripts/v62_predict_pdb_full_sequence.py --pdb /mnt/d/LMDesign_Official_Reference_20261023/examples/3uat.pdb --target-chain A --binder-chain B --checkpoint results/v62_midlayer_gatv2_seed7.pt --graph-cutoff 8 --iterations 5 --out results/v62_reproduced_smoke.json

Local new 12 Å ESM/graph cache is regenerable and not committed to Git, like original pretrained CMLM/ESM weights. Original PR #5/#6, negatives and sealed final holdout remain preserved.

## Decision

**Working model and completed failure diagnosis, not a validated improvement.** Better performance will require train-only target-conditioned supervision that distinguishes matched from mismatched target interfaces, a family-disjoint external evaluation, and a mechanism that meaningfully alters predictions when informative target geometry changes. Raising the gate, moving the adapter earlier, or adding more edges alone have not made GATv2 better than simple averaging.
