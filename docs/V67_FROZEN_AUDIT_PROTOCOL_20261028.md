# V67 frozen graph-information audit — 2026-10-28

## Purpose, fixed before analysis
Determine whether our *trained graph branch*, conditional on the frozen pretrained CMLM and ESM2 structural correction pathway, carries useful spatial alignment information on original FIT examples. Audit without retraining or using the previously revisited VALIDATION panel, publisher TEST, native binder identities as model inputs, or prospective target-binding claims.

Historical results are fixed and must remain unchanged: V65 four-seed GATv2-minus-mean interface gain was -0.380 percentage points; V66 repaired GATv2-minus-mean +0.235 pp but V66-minus-no-graph -2.245 pp on the 128 DEVELOPMENT validation structures. A one-seed +1.29pp exploratory V65 advantage is not independently confirmed. The strongest available four-seed reference is the original no-graph trained correction pathway.

## Frozen sample and models
- Read only the original 935 FIT structures and the FIT-only pretrained CMLM feature cache; verify same IDs and sizes. Select exactly **128 FIT complexes** deterministically: sort by SHA-256 of UTF-8 string `v67-20261028:` + example ID; take first 128. No selection by observed performance. Do not read any VALIDATION or final publisher TEST.
- Frozen pretrained authentic ESM2 t6 8M and public pretrained CMLM checkpoints, no gradient updates.
- Evaluate existing V66 repaired masked GATv2 and masked mean checkpoints for seeds **11, 23, 37, 51**. Compare existing V65 no-graph checkpoints for those same seeds, and unmodified CMLM structural prior on identical FIT examples. This is **post-fit diagnostic**, not held-out accuracy or prospective generalization.
- Same model weights and head throughout each graph counterfactual; no retraining.

## Predeclared interventions
For each V66 arm (gatv2, mean) × seed × sampled FIT structure, score the identical frozen model in three modes:
1. **intact** graph with correct antigen-node identity/edge alignment (exact original model).
2. **graph-zero** model intervention: replace `GraphESM.graph.forward` output with `torch.zeros_like(binder)` while keeping the *original trained adapter/head weights unchanged*. This isolates dependence on graph branch in that trained model; it is out-of-distribution and is NOT the separately trained V65 no-graph arm.
3. **target-node-shuffled**: randomly permute the FIT antigen-structure encoder node embeddings `feat["target_h"]` using deterministic seed derived from (`seed`, `id`) with fixed edge topology, geometry, binder node embeddings, *and pretrained CMLM logits unchanged*. Only the graph's antigen feature-to-edge alignment is altered. This does **not** represent a self-consistent physical antigen mutation; it's an information-disruption diagnostic.
Metrics in each mode: per-complex macro native AA recovery and macro contact-AA recovery and contact NLL. Native binder sequence is **only** used to calculate the post-hoc FIT evaluation metric, never as input to CMLM or ESM2 predictions. Report paired FIT means and fraction improved, separately across seeds, each arm and intervention.
Check the counterfactual actually changes output logits for some cases; if not, it is a no-op, not evidence of zero information.

## Interpretations and decision
- If intact graph outperforms zero/shuffled on FIT, the trained adapter uses graph/alignment signals **on FIT**. This by itself does not imply generalization or de novo binder success. If it underperforms, trained extra graph branch may be damaging even on FIT; preserve result.
- Compare existing earlier independent DEVELOPMENT 128 validation scores **only descriptively** without scoring new candidate settings there. Do not choose hyperparameters or seeds using those revisited labels.
- Conditional graph information over CMLM isn't proven by mere perturbation: CMLM already saw the solved protein complex; exact training-family independence beyond FIT/VAL partition and upstream pretraining contamination are unverified.
- Audit errors and limitations openly. No validation/test use; no new training or extra GPU required.
- Commit protocol and diagnostic source before computation; commit raw per-FIT-complex diagnostics, summary, SHA-256 and reproduction notes afterwards. Do not touch original PR #5/#6/V65/V66 branches or original sealed publisher TEST.
