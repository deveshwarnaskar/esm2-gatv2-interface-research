# V73 descriptive four-fold family cross-fitting audit

Audits the same fixed selected disagreement graph rule against matching no-graph logit averages on the entire original 935 FIT samples, using model checkpoints trained **excluding each evaluated family**.
This audit uses frozen per-complex metrics only; it does not retrain models or touch the separately visited 128-development-VAL or sealed original publisher TEST.

| Heldout family fold | Complexes | Families | Base interface | Gated interface | Pairwise gain |
|---|---:|---:|---:|---:|---:|
| A | 189 | 1 | 59.157% | 59.729% | +0.572 pp |
| B | 178 | 22 | 56.589% | 57.273% | +0.684 pp |
| C | 395 | 1 | 62.065% | 62.277% | +0.213 pp |
| D | 173 | 20 | 57.455% | 57.607% | +0.153 pp |

**All 935 cross-fitted per-complex macro interface:** base 59.5815% vs gated 59.9455%, paired gain **+0.3640 pp**.
Macro full-sequence gain +0.1028 pp; contact NLL change +0.00038.
Macro **equal-family-weight** interface gain across 44 families: +0.6788 pp.
Family signs: 24 positive, 15 negative, 5 equal.
Descriptive 6000x family-bootstrap 95% macro-complex interval: [+0.1585, +0.6877] pp.
Descriptive 6000x family-bootstrap 95% equal-family interval: [+0.0777, +1.4318] pp.

## Selection and scientific limitations
The V71 recipe was selected based on the A/B/C panels from multiple frozen alternatives; including these panels in a new bootstrap does NOT make the interval a valid independent post-selection confidence interval. D was precommitted as a distinct fourth-family test, and is stronger than rerunning A/B/C.
Each family's model was trained excluding that family, but two seeds and fold training sets overlap. The exact publisher independent TEST is still untouched and encrypted. Pretraining overlap unverified.
All observed improvements concern *native sequence recovery on solved complex backbones*, not measured affinity or de novo binder activity. The additional graph module remains a custom, single-head GATv2-style mechanism. No proven global novelty.
All previous V65–V70 negative results preserved; this is not a justification for changing holdout rules.

## Fourth-family-only uncertainty

Within V73's new 173-complex D holdout, mean interface gain +0.1525 pp across 20 family clusters. Family signs: 10 positive, 9 negative, 1 equal. Descriptive 6000x family-bootstrap interval: [-0.3556, +0.7343] pp. The interval must not be interpreted as publisher-level external confirmation.
