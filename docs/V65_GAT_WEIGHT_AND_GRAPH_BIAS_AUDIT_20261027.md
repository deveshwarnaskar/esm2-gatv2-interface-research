# V65 GATv2 training audit: trained weights and noncontact-message defect — 2026-10-27

## Question
After the preregistered four-seed replication showed no reproducible GATv2 benefit, was the graph branch actually trained, and could implementation behavior have undermined the comparison?

## Direct evidence from saved checkpoints
The actual V65 checkpoint was trained for **3,740 steps / four complete FIT epochs** per arm. Frozen official CMLM encoder and decoder and frozen ESM-2 8M were not fine-tuned; custom, randomly initialized GATv2-*style* graph attention and residual adapter were trained from scratch. This is not finetuning an independently pretrained GATv2 model.

For seed 11, recreating the model after torch.manual_seed(11) and comparing checkpoint tensors against their initial tensors gave L2 norms for weight change:
- GATv2 graph.q.weight: **4.886549**
- graph.k.weight: **3.672196**
- graph.v.weight: **3.977776**
- graph.edge.weight: **0.511384**
- graph.score.weight: **0.566506**
- graph.out.weight: **3.170892**
- graph_fc.weight: **8.639718**

All are nonzero; attention-specific weights were updated. For mean-graph seed 11, graph.q, graph.k, graph.edge and graph.score were **unchanged**, because the mean branch does not use those attention-scoring layers. For no-graph seed 11, all tested graph projections were unchanged. This confirms that the graph-specific attention pathway did participate in training in the GATv2 arm, rather than merely the terminal prediction head.

Original seed-7 GATv2 optimizer checkpoint has state for 24 parameter tensors with all reported optimizer step counters at 3,740. This corroborates training, but later seed checkpoints omit the optimizer state; the initial-vs-final weight comparison above directly tests learned changes.

## Newly identified implementation issue
Inspect `scripts/v65_train_replicates_fit_only_20261027.py`:
- `CrossGraph.forward` computes edge messages only for binder positions in graph.edge_index.
- Positions with **no edges** have zero accumulated messages.
- But `self.out` is a biased Linear transform of the message, followed by `self.norm` LayerNorm; `self.norm(self.out(torch.zeros(...)))` need not be zero after training.
- That nonzero signal is projected into `GraphESM` and injected into the frozen ESM-2 transformer's intervening states even for residues with no antigen graph neighbors.
- By contrast, the no-graph control returns literal zeros.

Observed on the first **FIT** complex using seed-11 trained weights: **32 binder positions have graph neighbors, 89 have none**. Mean L2 norm of graph output for no-neighbor positions: **11.97431** (GATv2), **11.98326** (mean graph), **0.0** (no-graph). The magnitude is a hidden feature-vector norm, **not predicted affinity, model loss, accuracy, or evidence of causal degradation**.

**Interpretation:** the intended isolated comparison of antigen-contact graph evidence versus no graph is confounded by a learned nonzero signal on residues with no graph neighbors. There are other architectural/effective-parameter differences between controls too. This is a plausible mechanism for negative transfer and a reason to repair/retest the implementation, **not proof the sole cause of the negative result**.

The no-graph model is not antigen-blind: frozen CMLM structural features still receive the complete complex backbone and antigen identities. Its advantage therefore does not establish that structural antigen context has no value.

## Frozen historical result, still authoritative
On four prospectively independent seeds, GATv2 beat mean graph on only 1/4 seeds (mean interface recovery difference **−0.37994 percentage points**) and was below no-graph for all four (mean difference **−2.43536 percentage points**). The hypothesis gate FAILED; do not relabel that completed experiment as a success because of this audit.

## Suggested next protocol (NOT EXECUTED)
1. Pre-register a new V66 control that explicitly masks graph outputs to **zero at binder positions with zero neighbors**, applied equally to attention and mean aggregation.
2. Assert on randomized/no-edge structures that all graph-message contributions remain zero where no edges exist; inspect direct gradients to attention parameters. Separate effective trainable parameter counts and time for each arm.
3. Preserve original V65 checkpoints unchanged and run same four FIT-only seeds against no-graph; validate with locked development rules. Never train on reserved VALIDATION or unseal the publisher TEST. Document pretrained-CMLM sequence contamination and the solved-backbone limitation.
4. If this repaired comparison also fails, preserve the negative result. No publication/novelty, experimental affinity or de novo claims.

## Reproducibility
A local diagnostic script is archived as `scripts/v65_audit_gat_actual_training_20261027.py` (needs the original FIT assets and trained checkpoints already documented elsewhere, including the small FIT-only smoke cache). The diagnostic did **not** access the publisher TEST or validation labels; the new audit read trained checkpoints and the first FIT example only.
