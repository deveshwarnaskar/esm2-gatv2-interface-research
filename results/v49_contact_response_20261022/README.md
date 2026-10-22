# V49 + contact-conditioned GATv2 inside ESM-2: measured-response experiment

## Implemented change

Frozen V49 provides the external response baseline, mutation-response memory, policy regime/selection features and allowed-anchor fit evidence. A separate three-fold source-context crossfit estimates mutation-level transfer reliability, excluding the held-out source context from its fit and excluding its calibration anchors from risk evaluation. Reliability is a heuristic, not a calibrated probability.

The trainable GATv2 receives policy/mutation evidence through contact-specific attention AND edge values inside official frozen ESM-2 8M after layer 3. All graph projections and evidence weights train against measured response residuals. A new mutation-specific readout consumes the final ESM hidden-state change, rather than equating native amino-acid logit margins to the assay. The internal arm has no direct evidence-to-head feature bypass. It returns V49 exactly at zero reliability or no contacts.

## Fixed experiment

Three reused structural partner contexts FOS/JUN/ATF2. Each outer model trains on 588 measured mutation responses from the other two structured contexts. V49 baseline sees all 51 other contexts and the same 12 allowed target measurements. The remaining 282 target measurements are scored after fitting. Three seeds, three arms, 100 fixed updates, LR 0.001; no winning seed or checkpoint chosen. No original protected final holdout is scored.

Structural templates 1FOS, 1JUN and 1T2K have preexisting documented construct/coverage limitations. FOS and ATF2 templates carry one aligned residue mismatch versus assay constructs. They are not exact structures of the assay constructs. All three contexts were studied before this experiment: this is exploratory, not a new sealed confirmation.

## Results (all seeds averaged)

| Method | Macro Spearman up | Macro MAE down | Precision at 10 up |
|---|---:|---:|---:|
| V49 | 0.877989 | 0.407350 | 0.533333 |
| internal | 0.716392 | 0.477564 | 0.288889 |
| graph_only | 0.729782 | 0.484965 | 0.311111 |
| late_fusion | 0.736871 | 0.486695 | 0.366667 |

| Partner | V49 | Internal V49/GATv2/ESM2 | Graph without internal evidence | Late fusion |
|---|---:|---:|---:|---:|
| FOS | 0.949830 | 0.832332 | 0.872787 | 0.886014 |
| JUN | 0.958736 | 0.878479 | 0.876931 | 0.866937 |
| ATF2 | 0.725402 | 0.438365 | 0.439628 | 0.457662 |

## Causal diagnostics

Mean absolute score changes over the scored mutations, averaged over all contexts/seeds. Target identity shuffle preserves the graph and geometry while reassigning target ESM states. Edge-feature permutation is not a physically plausible alternative pose.

| Arm | Remove evidence | Shuffle target identities | Shuffle edge geometry |
|---|---:|---:|---:|
| internal | 0.00488117 | 0.07277661 | 0.00489195 |
| graph_only | 0.00000000 | 0.07410764 | 0.00499009 |
| late_fusion | 0.05434156 | 0.05382430 | 0.00524668 |

## Decision

NO_SUPERIORITY_ESTABLISHED. Even a positive macro result in three previously examined related contexts would require new independent contexts/families and a fresh exact-mechanism prior-art audit.

Known-reference mutation-response predictions only. No newly designed proteins, independent family generalization, structure-prediction improvement, best-model or exact-mechanism novelty claim. Eight focused tests cover calibration-only target inputs, masked source-error exclusions, gradients through real ESM-2 into graph/evidence pathways, single-neighbor response effects, no-contact fallback and zero-reliability fallback.
