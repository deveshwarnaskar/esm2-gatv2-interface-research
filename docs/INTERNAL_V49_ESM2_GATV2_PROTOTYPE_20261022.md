# Internal V49 -> target-interface GATv2 -> frozen ESM-2 connection (2026-10-22)

## What has been implemented — not just output reranking

Added isolated prototype `src/interface_esm/v49_internal_adapter.py` using **actual existing frozen V49 score inputs**, the original **3D target-to-binder GATv2 interface-graph structure**, and the **genuine ESM-2 Transformer intermediate-layer PyTorch hook**. No replacements or changes to `src/v49_ra_sact_reference.py`, `src/interface_esm/model.py`, the previous adapter, the original protected final holdout, or prior negative results.

The new `V49InternalGATv2` subclasses `CrossInterfaceAdapter`. It embeds a binder-position × amino-acid mutation-response panel (20 possible substitutions per binder residue) with an explicit available-entry mask. The numerical predictions originate from the unchanged V49 source-only policy for compatible mutation identities.

For a receiving binder residue i, the attention logits are influenced **before message aggregation** by the V49 response representation at position i:

```text
z_i = Embed(standardized V49 responses_i, available_mutation_mask_i)
s_ij = w_score^T LeakyReLU(Wq*binder_i + Wk*target_j
        + Wedge*geometric_features_ji + tanh(g_attn)*z_i)
m_i = weighted_sum_j(softmax_j(s_ij), target/geometry values_ji)
h'_i = h_i + tanh(g_base)*Wo(m_i) + tanh(g_v49)*Wresponse(z_i)
```

That h'_i is inserted after a real internal frozen ESM-2 Transformer block and consumed by its **remaining Transformer blocks and original amino-acid output head**. Therefore V49 can affect both: (1) the computation *inside* GATv2 attention and (2) the ESM-2 internal hidden states. This is deliberately different from score fusion or last-stage reranking.

The three scalar gates are independently ablatable and start at zero. With no V49 panel the original trained GATv2 logic is reused identically; with no trained gates the model is initially the native ESM-2 predictor. Missing responses are zeros with a separate availability mask, so an actual zero response is not confused with missing evidence. All numeric features are normalized over available entries within a panel, **not** presumed comparable across different assay types.

`panel_from_v49_predictions(known_reference, mutations, predictions)` refuses implicit mutation offset conventions. The caller must supply **zero-based binder-local indices** and matching known reference wildtype residues; invalid, duplicate or out-of-range identities fail closed. The bridge can consume a real `v49_ra_sact_reference.predict_unseen_target(...)` output directly as long as these external mutation IDs have been explicitly aligned.

`V49ConditionedInterfaceESM` uses the actual `InterfaceESM` frozen-ESM Transformer-hook machinery with an extended call to the V49-aware adapter. ESM-2 is frozen, but gradients propagate through it to the adapter. This makes a trainable internal component rather than a post-hoc filter.

## Critical task alignment and no-label-leak contract

Frozen V49 predicts experimental/computational *mutation-response endpoints*, indexed by substitutions **relative to a known wildtype/reference sequence**. The original CIGAT-ESM2 Gate C tested masked-native-residue reconstruction. If the model were given V49 features at a masked native position, the mutation ID's wildtype itself would reveal the target label, invalidating that benchmark.

Therefore `V49ConditionedInterfaceESM.forward` rejects any input where V49 features are supplied at a masked binder residue. If only a partial response panel exists, its rows can be absent and the rest of ESM-2 can still run. For meaningful design evaluation, prefer **known-reference variant prediction** with true withheld mutation-response outcomes, not masked-native reconstruction that could leak reference identities.

The V49 response scores are **not automatically folding energies, docking probabilities or binding-affinity measurements**. The model has a meaningful scientific interpretation only when the response endpoint and reference sequence are aligned with the downstream evaluation.

## Evidence: actual executable software tests

**Seven tests passed** in `tests/test_v49_internal_adapter.py` under the previously installed fair-esm + PyTorch WSL environment:

1. Exact mutation-index/wildtype mapping, explicit missing-value mask, duplicate detection.
2. Exact zero-start identity and nonzero trainable gate gradients.
3. No-V49 fallback to the original GATv2 adapter, including when gates are nonzero.
4. V49 changes intermediate **GATv2 attention outputs**, with independent response-hidden branch.
5. Genuine pretrained **official ESM-2 8M** receives V49-conditioned hidden states; output logits change; masked-label leakage blocked; hooks cleaned.
6. Actual archived V49 `fit_source_policy` and `predict_unseen_target` operators are executed on **explicitly synthetic** numerical source landscapes, then converted to binder-residue score inputs.
7. A second real frozen ESM-2 internal forward verifies that V49-dependent GATv2 attention changes final amino-acid logits, and backpropagation reaches the trainable response projection while pretrained ESM weights remain frozen.

The graph in these integration tests is **synthetic**, to verify software causality and gradients, not a real bound target complex. No quantitative biological improvement, de novo success, target selectivity or structural sensitivity conclusion follows.

## What remains to run a meaningful numerical experiment

There is currently **no validated joined cohort** simultaneously supplying (a) frozen V49 source/matched target mutation panels, (b) explicit wildtype-aligned mutation IDs for the bound binder chain, (c) known target–binder 3D interface geometry, and (d) an independent held-out response or candidate-success endpoint. The JUN 52-context mutation landscape and the PINDER interface masked-residue cohort have incompatible tasks and source information. We did not fabricate matching 3D geometries or misuse the sealed holdout.

The next experiment needs a **single, task-matched** family dataset. In that dataset, compare sequence-only pretrained ESM-2, real interface GATv2, V49 alone, the response-conditioned internal model, and an equal-budget post-hoc score fusion. Include missing-V49, shuffled mutation-response, shuffled geometry, base-gate-off and V49-gate-off controls. New data and independent family replication must establish whether this internal architecture adds information beyond the old frozen V49 or ESM-2 model.

**Status: IMPLEMENTED INTERNAL SOFTWARE CONNECTION; seven software tests passing; NO REAL-DATA BENEFIT DEMONSTRATED.** The new integration is an experiment, not a proven architecture novelty claim; similar adapter and response-conditioning ideas have substantial prior art.
