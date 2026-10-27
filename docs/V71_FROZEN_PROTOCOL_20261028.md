# V71 preregistered family-heldout uncertainty/consensus graph ensemble (2026-10-28)

Status **BEFORE V71 evaluation or additional training**. Original V65–V70 positive/negative results immutable, publisher final TEST AES-GCM vault sealed and absent.

## Why V71
- V70 attempted **literal graph-residual reversal** on proteins never used for either trained model, and failed on all 4 fold×seed comparisons (−1.830 pp average interface recovery); raw GATv2 was −2.837 pp. Thus simple inversion is not a valid fix.
- Modestly confidence-limited positive graph mixing was +0.072 pp on two heldout folds but won only 2/4 fold×seed tests; it was not reliable.
- A stronger, distinct fixed hypothesis: **two-seed no-graph consensus predictions may be more reliable** than either seed alone, and graph information should be permitted to modify only residues on which those two no-graph models disagree or are uncertain.
- Don't choose blending weights or thresholds by prior V70 scores or repeatedly visited development VAL.

## Dataset and strict family exclusion
Only original 935 publisher TRAIN-derived FIT complexes, no existing development VAL, no original publisher TEST. All models trained afresh on their fold's training families only; original full-FIT V65 models MUST NOT be scored on internal FIT heldout labels.
- Fold A = 189 FIT examples, family 2, models in frozen V70 checkpoints for seeds 11,23 for no_graph/GATv2. Exact train 746, not touching 189.
- Fold B = 178 FIT examples, the same predeclared 22 families in V70, identical V70 frozen models for seeds 11,23. Exact train 757.
- Fold C = **395** FIT examples in family 165, deliberately not used as V70 fold evaluation and not consulted during V70 metric selection. Train 540 examples with `family != 165`. Train two seeds 11/23 × two arms no_graph/GATv2 (4 new models). Same original V68 model architecture, pretrained CMLM and ESM2 frozen, 4 epochs, AdamW 4e-4, weight decay 0.01; zero no-neighbor signal, binder-local SO(3)-consistent GAT edge input. All model states saved and hashed. The pretraining data exposure risk persists.
- Fold C is ONE very large family; it may differ from the much smaller families. Fold-level outcomes not independent in an iid sense; report per-family and size.

## Exact inference-only fixed ensemble choices
For each fold (A,B,C) compute on its excluded family examples four frozen prediction logit tensors: B11, B23 (no graph), G11, G23 (GATv2) using identically frozen pretrained CMLM feature cache. No model updates, no native binder tokens in model inputs.
- Base ensemble B = (B11+B23)/2.
- Graph ensemble G = (G11+G23)/2.
- **Graph 10%** = B+0.1(G−B).
- **Graph 25%** = B+0.25(G−B).
- **Inverse graph 10%** = B−0.1(G−B).
- **Disagreement-gated graph 25%** = B+0.25(G−B) **only** where B11 and B23 predict different top amino acids; B elsewhere.
- **Uncertainty-gated graph 10%** = B+0.1(G−B) **only** where B maximum softmax posterior <0.7; B elsewhere.
- Base-probability ensemble as secondary reference: 0.5 softmax(B11)+0.5 softmax(B23), report metrics using log(probs).

All weights, thresholds, masks are fixed now, before any A/B ensembles or fold-C scoring, and require no optimization using native heldout labels. Report individual no_graph seeds too.

## Frozen success assessment
Primary = macro native-AA interface accuracy at 10Å CA on all three excluded folds. Compared with the FIXED base logit ensemble B (strongest direct average) **on the same folds**. A graph-aided formula is considered a reproducible *internal* improvement only if it beats B by >0 in ALL three folds (3/3), has positive mean paired fold-level gain, and has no average full-sequence regression >1 pp. Report individual seed baselines and B mean/prob ensemble. Because six graph formulae are being compared, any positive gate remains exploratory and needs external fresh validation, not a novelty or binding claim.

If no graph recipe passes, stop claiming GAT improvement and archive the negative evidence. Still report any baseline ensemble improvement against the individual seed mean; it is an ensemble improvement, **not graph-specific**.

No direct final publisher TEST access and no adaptive tuning on the old 128 development-validation complexes. Followup may retrain on full 935 only after a single candidate is frozen on this internal family benchmark; any check on previously visited VAL is exploratory.
