# V14 paired-registration training follow-up — frozen protocol — 2026-10-08

**Status: FROZEN BEFORE FOLLOW-UP OUTCOMES. V14's original reconstruction-only smoke remains a negative result and is not reinterpreted. Novelty claim: NONE. Original validation/final holdout remain SEALED.**

## Why a separate follow-up is scientifically justified

The first V14 smoke used only native masked-residue cross-entropy. It showed a moving V14 gate but essentially zero registration utility. Independently, recent antigen-aware design work (AgForce, arXiv 2605.21610) explicitly identifies target/antigen blindness under ordinary per-position cross-entropy and uses objectives that force conditioning information to matter. The older CIGAT protocol also already treated correct-versus-matched-wrong geometry as a legitimate mechanism control.

Therefore this follow-up changes the **training objective**, not the V14 architecture, widths, data, seed, mask rule, registration transform, evaluation thresholds, or protected-data boundary. It is a new frozen recipe, not a rescue or overwrite of the failed reconstruction-only result.

## Frozen data/model boundary

Reuse manifest `cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13`: 234 train / 58 smoke-development, derived exclusively from the diagnosis train partition. Parent validation/test and original final holdout remain excluded.

Use exactly the same matched arms and settings as the previous V14 smoke:

- frozen ESM-2 8M;
- layer 3;
- CA cutoff 8 A;
- mask fraction 0.15, mask seed 49317;
- AdamW lr 0.001, weight decay 0.01;
- batch 4, gradient clip 1.0;
- seed 14;
- one CPU epoch;
- standard GATv2 hidden 64: 84,033 parameters;
- V14 hidden 86: 84,023 parameters.

## Paired training objective

For every training example compute masked cross-entropy on the observed registration, `CE_actual`, and on the deterministic within-neighbourhood one-step source rotation, `CE_roll`, using the same model weights, labels and mask positions.

The frozen per-sample objective is:

`L = CE_actual + softplus(CE_actual - CE_roll)`.

No margin and no tunable contrastive coefficient are introduced. The second term only asks the observed registration to become preferable to its matched reassignment; it does not encode the later +0.005 promotion threshold into training.

Both the standard adapter and V14 receive this identical paired objective.

## Frozen evaluation and decision

Evaluate the same actual and rolled family-macro NLL readouts as before. Reuse the exact prior promotion thresholds:

1. `V14 actual NLL - standard actual NLL <= +0.02`; and
2. `V14 registration utility - standard registration utility >= +0.005`.

Both must pass. If this separately motivated paired objective still fails, terminate V14 as the leading architecture rather than tuning it further. Do not change the seed, epoch count, coefficient, margin, widths, masks, roll transform or thresholds after seeing the result.

Passing would justify only a larger separately frozen development comparison; it would not establish historical novelty or independent experimental utility.
