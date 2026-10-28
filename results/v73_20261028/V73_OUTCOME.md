# V73 fourth family group D — independent internal confirmation (2026-10-28)

## Pre-registered rule and isolation

Fixed protocol and exact code/notebook committed in 3947026 BEFORE training or scoring new family D.
Internal FIT-derived family D: 20 families and 173 structures, all excluded from gradient training. Other FIT 762 used to train four new models (no_graph and binder-local GATv2, seeds 11 and23, four epochs each).
No existing full-FIT trained adapters used to score D. The original 128 development-VAL panel was not accessed, and original encrypted publisher TEST never opened/decrypted/mounted.

Only one locked graph recipe scored vs one reference: B = mean of two-seed no-graph logits, G = mean of two-seed local-frame GATv2 logits; final logits = B + 0.25*(G-B) **only where seed11/23 no-graph predictions disagree**.

## New FIT family-heldout native 20-AA recovery

| Metric | Two-seed no-graph | Disagreement-gated 25% GATv2 | Delta |
|---|---:|---:|---:|
| Macro interface (10Å) | 57.4546% | 57.6072% | +0.1525 pp |
| Macro full-sequence | 80.8331% | 80.9770% | +0.1439 pp |
| Macro interface contact NLL | 1.40383 | 1.40489 | +0.00107 |

Predeclared internal D gate: **PASS**.

## Interpretation

Even if positive, this is only within original publisher TRAIN-derived FIT, with upstream pretraining overlap not ruled out. Four internal holdout family regions have different sizes and train sets partly overlap.
No publisher TEST or unseen generated binder pose evaluated. Retrospective native AA recovery is not binder affinity, physical activity, or verified method novelty. Family cluster variation may be large.
The selected rule was discovered via multiple V71 candidate formulas; positive selected-rule replication is stronger than an unselected panel score but does not remove multiple-comparison or repeated-development risks.
V65–V70 negative results, V71 internal selection, V72 visited-VAL exploratory positive are all preserved exactly. Do not cherry-pick one fold.

## Evidence

Four saved trainable model checkpoints, Kaggle execution log and train reports, frozen D prediction per-complex metrics, frozen summary, SHA256 artifact manifest.
