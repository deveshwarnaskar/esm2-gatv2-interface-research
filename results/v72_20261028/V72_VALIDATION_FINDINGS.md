# V72 fixed graph recipe replication on development VALIDATION (2026-10-28)

## What was frozen before evaluation

After V71 internal family-A/B/C (original FIT-derived, family-disjoint) positive selection, exactly one model recipe was selected and frozen in docs/V72_FROZEN_PROTOCOL_20261028.md, commit **4efd6b4**, BEFORE any V72 run.
Using original full-FIT pretrained/frozen ProteinMPNN-CMLM, ESM2, and fixed trained no-graph seed11,23,37,51 / binder-local GATv2 seed11,23 checkpoints. No new model training or hyperparameter adjustment on this set.
Rule: B=(B11+B23)/2, G=(G11+G23)/2. If argmax B11 != argmax B23 then add 0.25*(G-B); otherwise output B unchanged.
Original 128 development VAL complexes have been visited during older studies; this is a separate panel from the V71 family holdouts, but NOT previously untouched independent publisher TEST.

## Native inverse-folding accuracy on 128 development VAL structures

| Model | Macro full native-AA recovery | Macro 10A CA interface native-AA recovery | Contact NLL |
|:---|---:|---:|---:|
| No graph seed11 | 80.7989% | 59.5754% | 1.41101 |
| No graph seed23 | 80.8016% | 59.1548% | 1.41940 |
| No graph 2-seed logit ensemble | 80.9557% | 59.4471% | 1.40149 |
| No graph 4-seed logit ensemble | 81.0182% | 59.5176% | 1.39386 |
| V72 disagreement-only 25% graph correction | 81.1594% | 59.8624% | 1.39891 |

## Preregistered accuracy contrasts and uncertainty

Versus matching 2-seed no-graph ensemble: **+0.4153 percentage points** interface, descriptive 95% family-bootstrap **[-0.1570, +0.9566] pp**.
Versus stronger 4-seed no-graph ensemble: **+0.3448 percentage points** interface, descriptive 95% family-bootstrap **[-0.3648, +1.1270] pp**.
Full-sequence gain over 2-seed B: **+0.2037 percentage points**.
Fraction of positions where seed11/23 baseline predictions disagree: **5.286%**. Fraction where graph-assisted prediction changes the 2-seed ensemble top amino acid: **1.578%**.
Locked exploratory transfer check status: **PASS**. Both comparisons positive and full AA score not degraded.

## Scientific qualifications

The 95% family-bootstrap confidence intervals around the primary interface gain **cross zero**, so results do not yet establish statistically conclusive superiority on new protein families. These are descriptive family bootstrap intervals, conditional on the trained checkpoints and a development VAL panel previously visited many times.
The interface NLL of selected graph recipe **worsens slightly versus the four-seed no-graph ensemble**, despite improvement in native-AA argmax accuracy; calibration and probabilistic quality are not improved by all measures.
The positive recipe was selected from multiple predeclared V71 FIT-family formulas, so selection multiplicity persists. Further independent family/assay evaluation with fixed protocol is needed before novelty, de novo binder success, or functional binding claims.
The no-graph base is NOT antigen-blind: pretrained CMLM consumes antigen sequence and solved antibody-antigen geometry. This method is retrospective native inverse folding, not binding affinity.
Original publisher TEST remains authenticated-encrypted/sealed, never mounted, scored, opened, decrypted or copied into GitHub.
Earlier V65–V70 negatives, V71 family results, original PR #5/#6 and all prior research preserved.

## Files

frozen_validation_report.json, validation_per_complex.json, validation_execution.log, artifact_sha256.json. Reproduce using the pinned V65 no-graph and V68 local-frame GATv2 small adapter checkpoints already in ancestor GitHub evidence branches; original public pretrained CMLM/ESM assets are external dependencies.
