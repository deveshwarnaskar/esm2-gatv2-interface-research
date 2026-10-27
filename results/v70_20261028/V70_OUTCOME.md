# V70 family-heldout forward/reverse graph validation (2026-10-28)

## Scientific controls

Frozen protocol/source/notebook: docs/V70_FROZEN_PROTOCOL_20261028.md and commit 9034c96 **before** any new training.
Kaggle job: https://www.kaggle.com/code/deveshwarnaskar/v70-family-heldout-inverse-graph-20261028
Only publisher-TRAIN-derived FIT (935) mounted. Existing original separate development VAL and original encrypted publisher TEST never accessed.
Both base and graph models retrained from scratch with the **whole evaluation family excluded**, unlike previously full-FIT-trained checkpoints.
Fold A: 189 examples family 2; train 746. Fold B: 178 examples in 22 other families; train 757. Two seeds 11/23 each and two arms no_graph/local-frame GATv2: eight models, 4 complete epochs each, no leaking heldout labels to updates.
After checkpoints frozen, directly compare pure graph and predeclared fixed half forward/reversed logit blends plus confidence-limited blends. No adaptation on evaluation labels.

## Primary macro interface accuracy on internally held-out families

| Internal fold / seed | No-graph | GATv2 | +0.5 graph residual | −0.5 inverse graph | Uncertain positive | Uncertain inverse |
|---|---:|---:|---:|---:|---:|---:|
| A / 11 | 59.062% | 56.193% | 58.941% | 58.256% | 59.164% | 58.404% |
| A / 23 | 58.921% | 56.150% | 59.497% | 56.523% | 59.715% | 56.983% |
| B / 11 | 56.568% | 53.921% | 56.322% | 53.982% | 56.484% | 54.279% |
| B / 23 | 56.826% | 53.766% | 56.244% | 55.295% | 56.303% | 55.313% |

## Prespecified paired gain versus corresponding no-graph model

- gatv2: **-2.8366 pp**; 0/4 fold×seed evaluations positive; per comparison [-2.869, -2.771, -2.647, -3.060] pp, mean full accuracy difference -1.326 pp; gate fail.
- mix_positive_half: **-0.0931 pp**; 1/4 fold×seed evaluations positive; per comparison [-0.121, +0.576, -0.246, -0.581] pp, mean full accuracy difference -0.049 pp; gate fail.
- mix_negative_half: **-1.8303 pp**; 0/4 fold×seed evaluations positive; per comparison [-0.806, -2.399, -2.586, -1.531] pp, mean full accuracy difference -1.344 pp; gate fail.
- uncertain_positive_half: **+0.0723 pp**; 2/4 fold×seed evaluations positive; per comparison [+0.102, +0.794, -0.084, -0.523] pp, mean full accuracy difference +0.024 pp; gate fail.
- uncertain_negative_half: **-1.5994 pp**; 0/4 fold×seed evaluations positive; per comparison [-0.658, -1.938, -2.289, -1.512] pp, mean full accuracy difference -1.113 pp; gate fail.

**Result of preregistered internal positive gate: NO recipe passed**.

## Interpretation and limitations

This is FAMILY DISJOINT within the original development FIT, not publisher TEST or prospective generated-pose verification. Family A consists of one large group, B is a multi-family grouped panel, and their respective training partitions partially overlap.
A reversed logit residual cannot generally establish a novel inverse graph architecture. Sign flips in learnable linear projections are often reparameterizable. Here the sign is applied to **frozen trained model differences** without refitting on heldout labels, making the intervention interpretable.
Evaluation recipes and uncertainty threshold were frozen before this output; this is diagnostic hypothesis testing, not an individually tuned validation leaderboard. Repeat positive results on additional independent family pools and compare to strong baselines before publication.
The original CMLM pretraining data membership may overlap input structures or close homologs; split isolation within FIT does not prove total pretrained independence.
Native binder sequence recovery on solved complex geometry does not establish new binder activity, affinity, experimental binding or performance on RFdiffusion-generated poses.
Existing V65 through V69 negative results remain unmodified; original publisher TEST archive never decrypted, scored or uploaded.

## Evidence

family_heldout_report.json, per_complex/*.json for four heldout arms, 8 PyTorch checkpoints, Kaggle logs, artifact_sha256.json. No raw FIT/VAL/TEST structure or sequence file archived.
