# V73 preregistered fourth-family confirmation of the frozen V72 graph-assisted rule — 2026-10-28

Status: written BEFORE any V73 model training, scores or checkpoint inspection on the fourth heldout family group.

## Fixed prior results
- V71 tested fixed blends on three internal FIT-derived family holdouts A/B/C and found the no-graph-seed-disagreement-gated +25% graph-logit correction (three positive folds, +0.4898 percentage points mean vs two-seed no-graph).
- V72 froze that exact rule in commit 4efd6b4 before its separate development-validation evaluation and measured +0.4153 percentage points over matched two-seed no-graph and +0.3448 over four-seed no-graph on 128 development-validation complexes. Descriptive 95% family-bootstrap intervals cross zero. These results are encouraging, NOT statistically conclusive.
- Original V65–V70 negative mechanism results remain unchanged.

## New family panel, chosen without model scores
All 935 structures are original publisher-TRAIN-derived FIT. Existing family-connected IDs partitioned by V71: A = family 2 (189), B = listed 22 families (178), C = family165 (395). The **20 residual family groups** not in A/B/C constitute **D = 173 proteins**:
`10,1109,1258,1542,1574,1639,2047,2050,209,2124,2541,2575,346,362,43,51,591,663,708,880`.
V73 models for D train only on the complement (762 complexes, no D family ID) and never use any existing full-935 FIT-trained checkpoint. Two model seeds [11,23] and two arms [no_graph, binder-local GATv2] trained from fresh seeded adapter initialization. Original official pretrained ProteinMPNN-CMLM and ESM2-t6-8M weights frozen. Four epochs × 762 train structures each, AdamW LR 0.0004 weight decay 0.01; no parameter search. Only original private pinned FIT dataset attached to Kaggle; internet off. No independent publisher final TEST or separate 128 development VAL attached.

## Predefined only comparison
After all four D checkpoints are frozen, compute:
- `B11, B23` = raw 20-AA scores from no-graph models;
- `G11, G23` = raw 20-AA scores from local-frame GATv2 models;
- `B = (B11+B23)/2`, `G=(G11+G23)/2`;
- `mask_i = 1` if argmax B11 at residue i differs from argmax B23, 0 otherwise;
- **locked V72 graph recipe** `B + 0.25 * mask_i * (G-B)`. No other blend weights, thresholds or hyperparameter alternatives evaluated on D.
Metric: macro per-complex native sequence recovery at CA contact <10Å (primary), full native-AA recovery, contact NLL, per-complex model changes, descriptive bootstrap clustered by D's 20 family groups (secondary).
D positive criterion: graph-gated macro interface accuracy **strictly greater** than the same fold's two-seed no-graph ensemble, and no more than 1 percentage-point drop in macro full accuracy. No other recipe is chosen if it fails.

This is stronger *internal-family* evidence because D was not used to select V71's rule, but D is still part of original FIT and pretrained data exposures and earlier exploratory FIT analyses may overlap. D is NOT a novel independent external dataset and gives no functional or binding-affinity evidence. Do NOT use original 128 VAL or final encrypted TEST for further selection.
Only after D is evaluated, preserve entire evidence (all new checkpoints, model predictions summary, logs, SHA256s, failing or passing gate) on dedicated GitHub branch. No automatic merge of PRs or unsealing of the publisher's TEST.
