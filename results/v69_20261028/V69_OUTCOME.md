# V69 signed graph gating on frozen no-graph base — full results

## Preregistered, equal-budget execution

Frozen protocol: docs/V69_FROZEN_PROTOCOL_20261028.md committed BEFORE any V69 fitting (commit dc35b5d).
Frozen actual model, notebook and validation script in commit 75df5ba before FIT-only Kaggle launch.
Kaggle: https://www.kaggle.com/code/deveshwarnaskar/v69-signed-gated-graph-residual-fit-only-20261028

Private FIT-only 935 structures plus a separate private dataset with exactly four SHA256-pinned, previously trained no-graph adapter checkpoints. No VALIDATION or original publisher TEST mounted on training.
Original pretrained CMLM encoder/decoder, ESM2 t6 8M and per-seed no-graph base all **frozen**.
New trainable local-frame GATv2 graph correction uses a tanh signed uncertainty gate and a zero-initialized score head; bounded per-class correction absolute value <=0.50 logits, penalty 0.20 times mean squared correction.
Matched control: antigen node embeddings shuffled consistently per seed/complex, same edge topology, head/parameters/budget; NOT a physically valid antigen mutation.
Four fixed seeds x aligned/shuffled arms = eight training runs, each 4 epochs x 935 FIT steps, with optimizer AdamW LR 4e-4 and weight decay 0.01.

## Development VAL (128 previously visited complexes)

Macro native amino-acid recovery at residues within 10A interchain CA contacts; percentages, not affinity.

| Seed | Frozen no-graph base | V69 aligned graph | V69 shuffled-antigen control | Aligned gate-negative fraction |
|---|---:|---:|---:|---:|
| 11 | 59.575% | 59.811% | 59.491% | 36.5% |
| 23 | 59.155% | 59.211% | 59.462% | 65.4% |
| 37 | 59.517% | 59.586% | 59.427% | 0.0% |
| 51 | 59.812% | 59.384% | 59.902% | 0.0% |

## Prespecified contrasts (four-seed averages)
- aligned_minus_baseline: **-0.017 percentage points**, 3/4 seeds positive. Per seed [+0.236, +0.056, +0.068, -0.428]
- aligned_minus_shuffled: **-0.072 percentage points**, 2/4 seeds positive. Per seed [+0.321, -0.251, +0.159, -0.517]
- shuffled_minus_baseline: **+0.056 percentage points**, 2/4 seeds positive. Per seed [-0.085, +0.307, -0.090, +0.090]

Mean full-sequence change versus baseline: -0.051 percentage points.
Predeclared aligned-vs-baseline AND aligned-vs-shuffled exploratory gate: **FAIL**.

## Interpretation and limitations

A negative result does not show all GATv2 formulations are biologically useless. It shows this conservative head did not meet its precise preregistered development criterion on this panel.
The 'signed' scalar is not independently identifiable as a biological negative edge: class correction head already has positive/negative coefficients. A negative gate fraction alone doesn't validate an inverse biological mechanism.
The development VAL set was previously revisited repeatedly in V65-V68. Any positive result is exploratory and not untouched final-test confirmation. Native antibody sequence recovery on solved complexes is NOT binding affinity, experimental function or prospective de novo candidate success.
The frozen baseline already sees target geometry/antigen sequence through pretrained ProteinMPNN-CMLM; no-graph does NOT mean no target structural conditioning.
The original publisher TEST remains encrypted and sealed, never opened, scored, mounted on Kaggle or uploaded to GitHub. Existing V65-V68 negative results and historical records are preserved.

## Evidence

training_report.json, kaggle_execution.log, validation_report.json, validation_per_complex.json, 8 small adapter checkpoints in checkpoints/, artifact_sha256.json.
