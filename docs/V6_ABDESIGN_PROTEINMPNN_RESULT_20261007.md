# V6 AbDesign measured fallback: official ProteinMPNN result — 2026-10-07

**Decision: no consistent antigen-context gain on the frozen primary metric. Novelty claim: NONE. No successor training is authorized by this result.**

The blind official full-backbone ProteinMPNN predictions were committed before joining to assay outcomes. Evaluation then followed `V6_ABDESIGN_FALLBACK_EVALUATION_PROTOCOL_20261007.md` exactly on all 658 pinned ELISA mutation rows, 14 PDB panels and 13 exact antigen-sequence clusters. No measurement-schema row failed, no original validation/final holdout was used, and no model/case selection was performed from these outcomes.

## Primary result

Equal-PDB mean Spearman correlation with `log(elisa_mut_to_wt_ratio)` was:

- binder-only ProteinMPNN: **0.1839**; 13-cluster bootstrap mean CI **[0.0614, 0.3137]**
- full-complex ProteinMPNN: **0.1926**; 13-cluster bootstrap mean CI **[0.0562, 0.3349]**

The predeclared per-PDB paired difference `rho_complex - rho_binder` had:

- mean **+0.0087**
- median **-0.0363**
- 13-cluster bootstrap CI for the median **[-0.1582, +0.1447]**
- complex wins **5/14** PDBs; binder-only wins **9/14**; no ties.

Thus the primary benchmark does **not** show a stable ranking benefit from adding antigen context to ordinary ProteinMPNN. The small positive difference in the mean is accompanied by a negative median, more binder-only wins than complex wins, and a cluster-bootstrap interval spanning both signs.

| PDB | n | binder rho | complex rho | complex-binder |
|---|---:|---:|---:|---:|
| 1BJ1 | 58 | -0.0393 | -0.1955 | -0.1562 |
| 1BVK | 38 | 0.2380 | 0.1848 | -0.0532 |
| 2YSS | 56 | -0.0101 | -0.0523 | -0.0422 |
| 5F9W | 58 | 0.5107 | 0.1770 | -0.3337 |
| 5GGS | 51 | 0.2772 | 0.3886 | +0.1114 |
| 5GGV | 66 | 0.3001 | 0.4448 | +0.1447 |
| 6MFP | 36 | -0.2682 | 0.2806 | +0.5488 |
| 6NMS | 48 | -0.0094 | -0.3093 | -0.2998 |
| 6NMU | 46 | -0.0144 | 0.4141 | +0.4285 |
| 6RP8 | 28 | 0.4247 | 0.2124 | -0.2124 |
| 6XKR | 43 | -0.0462 | -0.0766 | -0.0304 |
| 7BEJ | 34 | 0.1594 | 0.1529 | -0.0064 |
| 7JMO | 60 | 0.5558 | 0.3976 | -0.1582 |
| 7KF0 | 36 | 0.4968 | 0.6772 | +0.1804 |

## Secondary descriptors

Equal-PDB mean Pearson correlation was **0.2199 binder-only** versus **0.2172 complex**. Equal-PDB mean direction accuracy was **0.6322 binder-only** versus **0.7058 complex**. Mean top-decile beneficial enrichment was **1.0116 binder-only** versus **1.0644 complex** over the 12 PDBs where the enrichment denominator was defined.

The direction-accuracy increase is retained as a secondary observation, but it does not override the preregistered primary rank-correlation result and was not a model-selection criterion. The enrichment values are close to one and do not establish useful candidate-selection gain.

## Interpretation

This is a **negative/mixed descriptive baseline result**, not proof that antigen context is useless. Individual systems such as 6MFP, 6NMU and 7KF0 improve materially with complex context, while others such as 5F9W and 6NMS worsen. That heterogeneity is exactly why family-level reporting was required.

The result is also compatible with the prior Janusz antigen-aware inverse-folding benchmark finding that existing inverse folders may use antigen context only weakly on measured antibody mutation tasks. It does not create a novelty claim: Hsu already compared antibody-only and full-complex inverse folding against measured binding, and the broader V6 collision audit rejects target correction, affinity supervision, gating or multistate differences as architecture novelty by themselves.

All 14 AbDesign systems are protected-family tainted in this project, so this benchmark cannot serve as independent family confirmation. AbDesign also provides source-specific ELISA ratios rather than direct Kd and has no matched target-independent protein-quality measurement. Therefore this result cannot rescue the failed V6 paired-data gate or authorize IQDI/APUIF/CIGAT training.

Evaluation artifact SHA256: `085d8daa1150f9e9a69d2cdb2eed5b593d0df5874f2409b9da8084402afd89d9`.

## Decision log

**FACTS:** 658/658 rows evaluated; 14/14 PDBs; 13 antigen clusters; complex wins 5/14 primary per-PDB correlations; binder-only wins 9/14; paired median delta -0.0363 with cluster-bootstrap interval spanning zero.

**FAILURES:** no consistent full-complex ProteinMPNN gain on the frozen primary metric; no independent-family confirmation; no paired quality-controlled target-allele training cohort.

**HYPOTHESES:** antigen context may help specific antibody/antigen systems or particular decision metrics, but a useful general rule would require prospectively independent measured families and matched quality controls rather than post hoc selection from these 14 panels.

**NOVELTY CLAIMS:** NONE.
