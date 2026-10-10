# Source-only calibration-design development challenge

Frozen standard D-optimal support selection on the existing benign yeast SH3 dataset.
Read docs/CALIBRATION_DESIGN_FREEZE_20261010.md for all equations, source provenance,
controls, validation and thresholds. Operator novelty: NONE. Original final holdout: SEALED.

Only new paths are added on our own branch. The earlier rank-transfer failure,
historical checkpoints and concurrent branches remain untouched. The pinned prior
rank report is used as a visible same-query comparator, not as target model input.

The runner refuses output overwrites, altered source/code pins, changed query
cohorts, or scoring without verification of an already-pushed freeze. Source-only
selection is recalculated within every inner training split. Results and failures
will be preserved without postscore tuning.
