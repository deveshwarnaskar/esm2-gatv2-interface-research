# bZIP54 synthetic-design reality-gap checkpoint — 2026-10-09

**Status: EXTERNAL RETROSPECTIVE DIAGNOSTIC. Novelty claim: NONE. No protected project holdout was opened.**

## Why this source matters

After the frozen V19-SR/V19-SR2 failures and the formal JUN structural-context gate failure, the project needs evidence about the real gap between computational target-specific design and measured specificity rather than another arbitrary network head. The 2025 human bZIP network study is a strong external source because it spans the full 54-member human bZIP family, includes systematic mutational measurements, trains a sequence-based binding predictor, and experimentally tests synthetic bZIP designs. Its public analysis repository is `gdiss/bZIP`; this checkpoint pins revision `7421f522c7efb050d9cd636516c58d1f2ac88f1c`.

For the fast diagnostic we use only GEO `GSE306110` Table S3 (`GSE306110_TableS3_synthetic_bZIPs.txt.gz`, SHA256 `1ef699ff6c9e58715eb2e05be367651a6087ba65c9cb9d69c3b30d3887dcd93e`). The much larger Table S1 is being acquired separately and is not required for the numbers below.

## Reproducible retrospective diagnostic

`scripts/external_data/audit_bzip54_synthetic_reality_gap.py` reads the public Table S3 bytes and, for each named `_targeting_` design whose intended target was measured, ranks all measured partner contexts by experimental `logFC` and independently ranks them by the released `Predicted logFC`. This ranking analysis is ours and is explicitly post hoc; it is not presented as the source paper's preregistered endpoint.

The table contains 5,240 rows, 99 design names, 54 partner contexts, and 4,098 rows with both finite prediction and measurement. Seventy-eight targeted designs have a measured intended target.

### Intended-target ranking

Released prediction ranks the intended target:

- top 1 in **72/78 = 92.31%**;
- top 3 in **73/78 = 93.59%**;
- top 5 in **77/78 = 98.72%**;
- top 10 in **78/78 = 100%**.

Measured `logFC` ranks the intended target:

- top 1 in **33/78 = 42.31%**;
- top 3 in **45/78 = 57.69%**;
- top 5 in **50/78 = 64.10%**;
- top 10 in **56/78 = 71.79%**.

There are **39** designs predicted to rank the intended target first that do not rank it first experimentally, and **27** predicted top-5 cases that fall outside the measured top 5. Across all 4,098 finite prediction/measurement pairs, Pearson correlation is `0.5770`.

The measured intended-target margin against the best measured off-target is negative on average (`-1.2773`) and at the median (`-0.7186`); only `33/78 = 42.31%` have a positive intended-target-versus-best-off-target margin.

## Scientific interpretation

This is a concrete external example of the prediction-to-experiment gap that the project ultimately wants to reduce. It does **not** mean the source method has a 42% biological success rate: this diagnostic uses our stricter within-panel intended-target rank-1 criterion, not the paper's full experimental success definition.

It also raises the novelty bar. Generic partner-aware bZIP prediction, target-specific synthetic bZIP design, and sequence-only learning of this interaction network are already prior art. A publishable architecture cannot be another generic target-conditioned sequence scorer.

## Consequence for the architecture search

The next candidate must attack a failure mode that the released predictor does not already solve and must be evaluated against released prediction values, not against a weak straw baseline. The strongest evidence-driven direction is a **failure-aware correction/selection mechanism whose signal is tied to experimentally observed prediction residuals or to independently justified structural context**, with family/target separation and an explicit abstention/ranking endpoint. Generic uncertainty filtering by itself is also prior art and is not a novelty claim.

The full Table S1 acquisition is being retained as the next data gate. Before any new model is fit, define the split and exact baseline using source identities only; do not select cases from the synthetic-design outcomes above.

Raw machine-readable diagnostic: `results/bzip54_synthetic_reality_gap_20261009/result.json`.
