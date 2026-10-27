# V65 matched-control replication: NEGATIVE mechanism result — 2026-10-27

## Pre-registration and experiment

Pre-registered protocol: docs/V65_MATCHED_SEED_REPLICATION_PROTOCOL_20261027.md.
Frozen training code: commit 3708736. Frozen validation script: commit f7eefa9.
Original seed-7 result was exploratory discovery, not an independent replication.
Private Kaggle job: https://www.kaggle.com/code/deveshwarnaskar/v65-vhh-fit-only-matched-controls-and-seeds

13 additional GPU fits completed: seed 7 no-graph plus seeds 11,23,37,51 x 3 arms. All 4 epochs and all 3740 steps per fit.
Elapsed training job computation: 889.73 seconds (14.83 min).
935 FIT examples only in training. 128 isolated VALIDATION structures used solely for frozen checkpoint scoring. Publisher TEST sealed and absent.

## Independent validation result

Primary endpoint: macro native amino-acid recovery at CA contacts <10 angstroms on 128 validation protein complexes.
Seed | GATv2 | Mean graph | No graph
--- | ---: | ---: | ---:
11 | 57.440% | 57.827% | 59.575%
23 | 56.477% | 56.935% | 59.155%
37 | 57.885% | 57.751% | 59.517%
51 | 56.516% | 57.325% | 59.812%

Four-new-seed mean: gatv2 57.080%, mean 57.460%, no_graph 59.515%.
GATv2 vs mean, paired new seeds: -0.387pp, -0.458pp, +0.134pp, -0.808pp.
Mean GATv2 minus mean: -0.380 percentage points; 1/4 independent seeds positive.
Mean GATv2 minus no-graph: -2.435 percentage points.

**PRE-DECLARED POSITIVE GATE: FAILED.** The discovery seed 7 advantage did not replicate; no-graph wins in all new seeds.

## Interpretation and limits

Graph models achieve lower FIT loss than zero-graph but fail the prospective VALIDATION recovery test. Training loss is not a generalization metric.
The no-graph model has a different effective optimization pathway: graph parameters exist but are unused; do not infer target geometry is useless in general.
Dataset uses solved native complex geometry and measures sequence recovery, NOT binding affinity, de novo binder design, or experimental success.
Upstream pretrained-model overlap is untested; training/validation exact sequence/PDB/family overlap audit is negative. The current CA-contact 10A endpoint differs from the draft 8A.
Both earlier failures and the latest negative result are preserved. Do not select seed 7 post hoc or claim architecture novelty.

## Evidence files

training_report.json: all 13 completed training records. validation_report.json: all 15 frozen checkpoints and family-bootstrap comparisons.
validation_per_complex.json: each protein's results across all model variants and seeds. kaggle_execution.log: real Kaggle completion.
checkpoints/: 13 small adapter state checkpoints; original seed7 mean/GAT checkpoints stored in parent evidence folder.
artifact_sha256.json: precise file hashes and lengths; raw datasets, private credentials and encrypted TEST vault are not committed.

## Decision

Freeze this negative replication and investigate graph ablation and upstream pretraining effects with a new pre-registered protocol. Do not use final test for exploratory tuning.
