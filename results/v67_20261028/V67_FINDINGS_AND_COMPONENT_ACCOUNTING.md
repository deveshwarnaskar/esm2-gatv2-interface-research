# V67: graph-information and generalization audit (FIT-only) — 2026-10-28

**Conclusion: trained graph models use spatially aligned structural node information strongly on FIT, but this is not associated with better accuracy on previously isolated development-validation proteins.** No new training or final holdout analysis was performed.

## Preregistration and provenance

Protocol: docs/V67_FROZEN_AUDIT_PROTOCOL_20261028.md; audit source committed before running as acd202a.
Sample: 128 original FIT complexes chosen deterministically by first 128 SHA-256 ordered v67-20261028:ID hashes among 935 FIT. Nothing selected by performance.
Compared frozen V66 masked GATv2 and mean adapter checkpoints, and frozen V65 no-graph adapter checkpoints, at seeds 11, 23, 37, 51.
Existing public pretrained CMLM and ESM2 8M used without updating weights. FIT-only CMLM precompute cache includes target/binder coordinates but native binder identity masked at input.
The graph-intact, graph-zero and antigen-node-shuffled interventions change frozen inference only. Native FIT binder sequences are used solely for diagnostic scoring.
No VAL/TARGET_TEST files loaded in V67 audit. The V66 development validation report is used only as a previously measured **historical comparison** and no model or thresholds were chosen with those outcomes.

## Per-arm accuracy improvement accounting

All rows refer to percent correct native residues on **resolved complex inverse-folding**, not affinity, binding or de novo protein generation.

| Component / architecture | Mean FIT sample interface | Previously measured development VAL interface | FIT-minus-VAL gap | FIT sample full | Development VAL full |
|:---|---:|---:|---:|---:|---:|
| Pretrained CMLM only | 45.99% | 47.71% | -1.72 pp | 51.65% | 53.67% |
| V66 corrected CMLM + ESM2 + GATv2 | 88.53% | 57.27% | +31.26 pp | 93.01% | 79.56% |
| V66 corrected CMLM + ESM2 + mean graph | 88.43% | 57.03% | +31.39 pp | 92.98% | 79.56% |
| V65 CMLM + ESM2 trained correction (no graph) | 84.55% | 59.51% | +25.04 pp | 91.57% | 80.80% |

### What changed from the original CMLM prior on the DEVELOPMENT validation panel

- Trained no-graph system: interface 59.51% (+11.80 percentage points vs CMLM), full 80.80% (+27.13 pp).
- Corrected V66 GATv2 system: interface 57.27% (+9.56 pp vs CMLM), full 79.56% (+25.89 pp).
- **GATv2-specific addition vs the identically seeded trained no-graph control:** -2.25 pp interface (negative). The original CMLM-to-trained gain cannot be attributed to GATv2 alone.
- Frozen ESM2, CMLM, structural residual projection and final head were not trained/ablated individually in this model family; do not assign independent accuracy gains to them without matched studies.

## Frozen intervention outcomes on FIT examples

| Trained graph adapter | Intact graph | Same model: graph output zero | Same model: antigen nodes shuffled |
|:---|---:|---:|---:|
| V66 gatv2 | 88.53% | 76.05% | 75.40% |
| V66 mean | 88.43% | 76.49% | 75.27% |

- GATv2 intact-minus-zero: +12.49 pp native FIT interface. Intact-minus-node-shuffled: +13.13 pp.
- Mean graph intact-minus-zero: +11.94 pp FIT. Intact-minus-node-shuffled: +13.16 pp.
- GATv2 antigen-node shuffle changes output probabilities: mean absolute per-class probability difference 0.008859; intervention is **not** inert.

## Interpretation and limits

1. The graph branch is **not frozen or unused**: it has a large **conditional-on-trained-FIT** effect. Strong dependence on correctly aligned antigen node embeddings establishes a computational response, not a novel biological mechanism.
2. The graph arms fit the available FIT examples *better* than the no-graph arm, but score **worse** on the family-separated development VAL. This discrepancy is consistent with graph-specific overfitting, mismatch or out-of-distribution transfer failure; not proof that memorization alone caused it.
3. Graph-zero intervention is out-of-distribution for the graph-trained correction head and not the separately trained no-graph arm. Node shuffle breaks physical feature-to-coordinate alignment while leaving the CMLM prior and topology fixed. It is not a physically valid target mutation.
4. The previously visited 128 validation proteins are not untouched external test data. Historical FIT-minus-VAL gaps compare DIFFERENT FIT and VAL examples and are not calibrated statistical estimates. Publisher final TEST remains authenticated-encrypted and unused.
5. A no-graph branch still knows the target complex through pretrained CMLM structure. It is not an antigen-free or coordinate-free ablation.
6. Pretraining data contamination, family structural novelty, the learned interface bias, CDR-specific effects, and actual binding are not resolved. Avoid publishability or de novo effectiveness claims.

## Decision

**Do not increase training epochs solely to improve FIT accuracy.** Prioritize train-only evidence of conditional generalization failures and a new hypothesis about gating/untrusted graph information; pre-register before fresh training. Keep earlier negative V65/V66 results unchanged.

## Attached evidence

- fit_graph_information_summary.json, fit_graph_information_per_complex.json, fit_cmlm_baseline_per_complex.json
- local_frozen_audit_execution.log, artifact_sha256.json. All contain FIT-only metrics or metadata, no raw CIF/sequence datasets or publisher TEST.
