# V65 matched-control replication — PRE-REGISTRATION — 2026-10-27

This protocol is frozen before the additional training. Original V65 seed 7 is **exploratory discovery** and must be reported separately from prospective independent seeds.

## Hypothesis and controls
Does interchain learned attention (GATv2) consistently outperform uniform graph aggregation (mean) and a **zero-interchain-graph** residual-head control at native resolved VHH-protein interface residue recovery?

## Fixed inputs and schedules
- FIT: only 935 frozen SAbDab2 TRAIN-derived fit structures; no validation or test mounts in training. Separate 128 VALIDATION for post-training frozen-model evaluation only. Original publisher TEST vault never moved, mounted, decrypted or scored.
- Freeze ByProt ProteinMPNN-CMLM encoder/decoder and ESM2 8M; same solved native structural geometry and visible antigen sequence. Native binder tokens hidden at initialization.
- Fix preprocessing and reporting: N/CA/C/O, antigen length <=192, graph edges CA<12 Å, contact evaluation CA<10 Å. The deviation from draft 8 Å is documented, not erased.
- Matched model definitions: identical residual structural pathway, mean aggregation versus GATv2 attention; no-graph ablation explicitly sets graph message to zero. List parameter counts and compute differences transparently.
- Predeclare seeds **7, 11, 23, 37, 51**; seed 7 GAT/mean original checkpoints are already available and will not count as independent replication. Each new arm at each new seed: **4 epochs × 935**, same AdamW LR 4e-4, decay .01, contact loss multiplier 3.0. Train/validation metrics cannot be used for adaptive model tuning.
- Record all steps, epoch-wise loss, runtime, original model weight provenance, source partition SHA, code SHA, output model checkpoint SHA, software environment and GPU.

## Endpoints and decision
- Primary: paired GATv2-minus-mean **macro interface-native-AA recovery** over previously isolated 128 VALIDATION complexes.
- Secondary: GATv2-minus-zero-graph, full AA recovery, contact NLL, CDR-H3/native framework subgroups if annotations align, per-family uncertainty.
- Report **every seed**, not just best; mean/SD across seeds, family block bootstraps with 75 family clusters, parameter-size fairness. Positive gate: >0 improvement in at least four independent new seeds, with no large negative subfamily/structural degradation. If fail, preserve negative results and do not relabel the gate.
- Repeat validation only according to this frozen protocol. No new hyperparameter sweep, hidden cherry-picking or promotion of a one-seed confidence interval to a publication claim.
- No original publisher test until explicit user authorization and independent final lock. No prediction accuracy establishes real binder affinity, physical binding, novelty or experimental function.

## Initial state
Protocol only; replication runs not yet executed when first written.
