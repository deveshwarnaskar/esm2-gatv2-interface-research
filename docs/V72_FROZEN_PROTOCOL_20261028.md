# V72 frozen recipe transfer to independent development-validation split — 2026-10-28

Status: this protocol, exact implementation and checkpoint-selection rules committed **before performing any V72 evaluation**. The 128 development-VAL proteins were evaluated many times during V65–V69; this is a useful **post-selection replication on a distinct family-separated panel but NOT a never-inspected publisher independent TEST**.

## Internal evidence used to freeze one and only one graph recipe

V71 family-heldout internal screen from original 935 FIT-derived proteins chose the **predeclared** disagreement-gated 25%-graph blend, which passed its protocol's internal 3/3 family-heldout gate. Its mean improvement over a two-seed no-graph logit ensemble was +0.4898 percentage points interface, mean full-sequence +0.1013 pp, excluding the original VAL and publisher TEST. Multiple candidates were screened, so this is an *exploratory selected recipe*. All other candidates/negative results preserved.

## Frozen models (no training)

From *full original 935 FIT* checkpoint weights:
- Original V65 no-extra-graph seed **11,23,37,51** (four, for stronger ensemble baseline).
- V68 rotation-consistent binder-local single-head GATv2 seed **11,23**.
- Official pretrained frozen ProteinMPNN-CMLM structural encoder/decoder plus frozen ESM2 t6 8M.
All models use identical recorded published checkpoints and input definition as previously stored. No new gradient updates, no native antibody identities as input. Native sequence used only for scoring.

The V72 evaluator runs in D:/V72_Validation_Only_20261028, containing exactly 128 development VAL examples, these six model checkpoints, and frozen public pretrained model assets; no FIT data and no publisher final TEST.

## Exactly frozen rule

Let B11 and B23 denote raw 20-amino-acid logit scores from the two saved no-graph checkpoints, and G11/G23 those from V68 binder-local GATv2 checkpoints. Define B=(B11+B23)/2 and G=(G11+G23)/2. On each residue compute D=1 if argmax(B11) != argmax(B23), else 0. Final logits **B + 0.25 D (G−B)**. The 25% weight and disagreement mask were selected on the V71 FIT-only family holdouts and **must not be varied based on V72 results**. Do not score reversed or alternate thresholds on V72.

## Comparisons, metrics, locked decision

Primary: macro per-complex 10 Å CA interface native 20-AA recovery of the disagreement-gated blend minus the **2-seed no-graph logit ensemble B**.

Secondary:
- The same blend vs the **four-seed no-graph logit ensemble** (seeds 11,23,37,51) as a strong engineering baseline;
- B vs four-seed no-graph ensemble;
- macro full-sequence recovery and contact negative log likelihood;
- 75 connected-family cluster-block bootstrap descriptive interval on the paired scores; per-protein scores, fraction gated by seed disagreement, fraction predictions actually changed by graph.

Success reporting: report numeric benefit and bootstrap regardless of sign. Only call the V72 **exploratory transfer check positive** if the gated recipe exceeds BOTH 2-seed and 4-seed no-graph ensembles in macro interface accuracy with average full-sequence change vs B >= −1.0 pp. If no, preserve failure. **No alternative weighting or new training after inspecting this panel in this protocol**.

Scientific interpretation: Even a positive transfer check is retrospective sequence recovery on solved complex backbones, and old VAL has been visited repeatedly. It is not new de novo binder functionality, affinity, experimental binding or proven publication novelty. Original publisher TEST remains encrypted, sealed, not accessible or used.
