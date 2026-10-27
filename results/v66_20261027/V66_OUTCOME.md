# V66 zero-neighbor graph correction — measured results

Frozen protocol: docs/V66_FROZEN_PROTOCOL_20261027.md.
Code and evaluator committed before starting Kaggle.
Kaggle: https://www.kaggle.com/code/deveshwarnaskar/v66-zero-neighbor-masked-graph-controls-20261027

## Completed experiment

All 8 planned models completed 4 epochs of 935 FIT structures; training used no VALIDATION or TEST.
Unit tests confirmed exact zeros for graph output at non-neighbor positions.
Evaluation used 128 repeatedly visited development VALIDATION structures; this is not untouched final TEST.

## Per-seed macro interface native-AA recovery

| Seed | V66 GATv2 | V66 mean | V65 no graph | Original V65 GATv2 |
|:--|--:|--:|--:|--:|
| 11 | 56.890% | 56.037% | 59.575% | 57.440% |
| 23 | 57.180% | 57.137% | 59.155% | 56.477% |
| 37 | 57.173% | 57.845% | 59.517% | 57.885% |
| 51 | 57.835% | 57.117% | 59.812% | 56.516% |

## Predeclared paired contrasts (four seed means)

- newGAT_minus_newMean: +0.235 percentage points; 3/4 seeds positive; per seed: +0.853, +0.043, -0.672, +0.718
- newGAT_minus_originalNoGraph: -2.245 percentage points; 0/4 seeds positive; per seed: -2.685, -1.975, -2.344, -1.978
- newMean_minus_originalNoGraph: -2.481 percentage points; 0/4 seeds positive; per seed: -3.538, -2.018, -1.672, -2.695
- newGAT_minus_oldGAT: +0.190 percentage points; 2/4 seeds positive; per seed: -0.550, +0.704, -0.712, +1.318
- newMean_minus_oldMean: -0.425 percentage points; 2/4 seeds positive; per seed: -1.790, +0.202, +0.094, -0.208

Attention-specific V66 diagnostic gate: FAIL.

## Limits and interpretation

This is a native sequence-recovery experiment on solved antibody–antigen complexes, NOT affinity, new binding candidates or de novo design.
The historical V65 negative result remains unchanged.
This VAL panel has been visited in V65; any V66 positive result is exploratory diagnostic, not independent confirmatory evidence.
The no-graph baseline still receives structural antigen information via frozen pretrained CMLM.
Pretrained-model overlap, CDR-specific gains, and pose generalization are untested. Final publisher TEST remains sealed.

## Preserved reproducibility

Kaggle execution log and eight actual checkpoints, fit training report, validation report, per-complex results, SHA-256 manifest.
FIT, VALIDATION CIF, publisher TEST vault, credentials and public large pretrained checkpoints not committed.
