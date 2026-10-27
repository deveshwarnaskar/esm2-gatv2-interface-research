# V71 Family-held-out no-graph and graph ensemble report

Frozen protocol and evaluator committed in 899c16b BEFORE new fold C training and ensemble evaluation.
All raw dataset inputs publisher TRAIN-derived FIT only. Publisher TEST and separate development VAL never accessed.
Fold C 395 held-out examples, trained on 540 other FIT, two seeds each no_graph and local-frame GATv2, each four complete epochs and 2160 steps. A/B reused family-heldout V70 checkpoint weights.

## Per fold interface native AA recovery

| Fold | No graph seed 11 | No graph seed 23 | No graph logit ensemble | Graph 10% | Graph 25% | Reverse graph 10% | Disagreement graph 25% | Uncertainty graph 10% |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A (189) | 59.062% | 58.921% | 59.157% | 59.466% | 59.996% | 58.601% | 59.729% | 59.466% |
| B (178) | 56.568% | 56.826% | 56.589% | 56.902% | 57.001% | 56.544% | 57.273% | 56.902% |
| C (395) | 62.058% | 61.884% | 62.065% | 62.218% | 62.116% | 62.182% | 62.277% | 62.218% |

## Preregistered comparisons against no-graph logit ensemble

- base_probability_ensemble: +0.0217 pp, 3/3 folds positive; +0.024, +0.020, +0.021 pp; mean full difference +0.003 pp. PASS
- graph_ensemble: -1.1126 pp, 0/3 folds positive; -0.802, -0.818, -1.719 pp; mean full difference -0.583 pp. FAIL
- graph_10pct: +0.2588 pp, 3/3 folds positive; +0.310, +0.313, +0.153 pp; mean full difference +0.057 pp. PASS
- graph_25pct: +0.4344 pp, 3/3 folds positive; +0.839, +0.412, +0.051 pp; mean full difference +0.139 pp. PASS
- inverse_graph_10pct: -0.1609 pp, 1/3 folds positive; -0.556, -0.045, +0.118 pp; mean full difference -0.089 pp. FAIL
- disagreement_graph_25pct: +0.4898 pp, 3/3 folds positive; +0.572, +0.684, +0.213 pp; mean full difference +0.101 pp. PASS
- uncertainty_graph_10pct: +0.2588 pp, 3/3 folds positive; +0.310, +0.313, +0.153 pp; mean full difference +0.057 pp. PASS

Graph-specific 3/3 positive gate: PASS
No-graph seed ensemble over mean of individual seeds, pp per fold: +0.165, -0.108, +0.094.

## Scientific limitations
Family disjoint within original FIT training-derived data, not the publisher independent final TEST; Fold C is one large group, and fold training sets overlap.
The pretrained model may have seen homologous sequences; no prospective binding, affinity, protein generation, publication or independent novelty claim.
Multiple predeclared variants are compared; any favorable score is exploratory until an independent fixed-model confirmation.
Earlier V65-V70 negative results remain unchanged; original encrypted publisher TEST archive never accessed.

## Evidence
Four model checkpoints, fold C Kaggle log, family-per-complex scores across 3 folds, metadata and SHA256 file manifest.
