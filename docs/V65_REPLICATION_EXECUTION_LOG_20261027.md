# V65 replication execution log — 2026-10-27

## Before training

Frozen protocol: docs/V65_MATCHED_SEED_REPLICATION_PROTOCOL_20261027.md, committed in GitHub commit 1a7e704 before additional training.

Runner and exact notebook: commit 3708736; frozen validation evaluator: commit f7eefa9. An isolated CPU smoke test passed mean, GATv2 and no-interchain-graph controls with finite forward/backward losses before submitting.

## Submitted execution

- Kaggle private notebook URL: https://www.kaggle.com/code/deveshwarnaskar/v65-vhh-fit-only-matched-controls-and-seeds
- Kaggle version: 1
- Job submitted on October 27, 2026; Kaggle status RUNNING when last checked at 23:04 IST.
- Kaggle-generated slug differs from originally requested notebook metadata ID; status was verified with the actual generated slug.
- GPU enabled; internet disabled; attached Kaggle input exactly the private FIT-only dataset deveshwarnaskar/v65-vhh-fit-20261027.
- No validation/test source attached. Train notebook input gate checks all files and their hashes and rejects extras.
- New jobs: no-graph seed 7, and GATv2/mean/no-graph seeds 11/23/37/51 (13 additional model fits). Original exploratory seed 7 mean/GAT runs retained, not retrained.
- All planned fits 4 epochs × 935 structures, same learning rate and loss weighting. Internal cap 3,350 seconds. Save each checkpoint and a current training report.

## Outcome

Pending at initial commit. Do not infer success, training scores, model improvement, or validation accuracy from RUNNING. Download job outputs when complete; preserve any failures. Validation must use the committed frozen evaluator and may not access sealed publisher TEST.
