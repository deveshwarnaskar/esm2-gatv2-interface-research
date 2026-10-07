# V6 AbDesign AbDist fallback result — 2026-10-08

**Status: FROZEN RESULT. Novelty claim: NONE. Original final holdout: UNTOUCHED.**

This records the result of the already frozen protocol in `docs/V6_ABDESIGN_ABDIST_BASELINE_FREEZE_20261007.md`. It does not reopen the failed V6 paired measured-data family gate, the V5 LightDock gate, PR #5, PR #6, the exposed validation split, or the original final holdout.

## Frozen inputs and reproducibility

The evaluation used exactly the frozen 658 AbDesign single-mutant rows, 14 PDB panels and 13 exact antigen-sequence clusters. The primary outer split was leave-one-antigen-sequence-cluster-out. Hyperparameters were selected only inside each outer training set by the predeclared nested cluster CV. Endpoint semantics remain `Y = log(elisa_mut_to_wt_ratio)`; this is not renamed Kd or ΔΔG.

Verified input hashes:

- AbDesign source table: `a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e`
- blind manifest: `da33fa7ccce03b4557d5e6781aba2376f8849575b518b2d849886e7096a7529b`
- frozen ProteinMPNN evaluation: `085d8daa1150f9e9a69d2cdb2eed5b593d0df5874f2409b9da8084402afd89d9`
- pinned AbDist code: `9b7016336e646eb8d96293f253b08af0ad162d5f07cbd864ffb4ef1916086cf0`
- AbDist source commit: `59846f10c464284a8b09016425ccebb6435122f8`
- result JSON: `45626bf15d0f38b8dd3420a3fc4538f044f7a9ceb98992b1ccf032700d13c9ccc`

The complete evaluation was run twice independently from the same frozen inputs. Both runs produced the same SHA256 result JSON, confirming deterministic reproduction.

## Result

Across the 14 PDB panels, the equal-PDB mean Spearman correlation was `-0.0728912083`; the predeclared 10,000-repeat antigen-cluster bootstrap 95% interval was `[-0.2370554009, 0.0835279469]`.

The equal-PDB mean Pearson correlation was `-0.0683320050`, with bootstrap 95% interval `[-0.2421584793, 0.0950284063]`.

Mean direction accuracy was `0.7351759120`. Mean top-decile beneficial enrichment was `1.6831142461` across the 12 PDB panels for which the enrichment metric was defined.

The descriptive median per-PDB Spearman difference of AbDist minus binder-only ProteinMPNN was `-0.1994186225`, with cluster-bootstrap 95% interval `[-0.5281882868, 0.0240775357]`.

The descriptive median per-PDB Spearman difference of AbDist minus full-complex ProteinMPNN was `-0.2598658335`, with cluster-bootstrap 95% interval `[-0.5268983269, -0.0352273859]`.

## Interpretation

Under the frozen leakage-controlled antigen-cluster split, this assay-trained local-sequence AbDist baseline did not show reliable positive rank correlation on the AbDesign fallback. Its mean Spearman interval crosses zero and its point estimate is slightly negative.

The full-complex ProteinMPNN comparison is descriptively favorable to ProteinMPNN under the frozen paired per-PDB statistic, but this is not an equal-information contest: AbDist is assay-trained while ProteinMPNN is zero-shot. It is therefore a baseline diagnostic, not a superiority claim.

The positive direction-accuracy and top-decile-enrichment summaries do not override the failed primary rank-correlation result. AbDesign remains protected-family/overlap tainted and cannot establish independent-family generalization.

**Scientific consequence:** preserve this as a negative/diagnostic baseline. It does not authorize a target-conditioned successor, does not prove the current conditional architecture, and does not establish novelty.
