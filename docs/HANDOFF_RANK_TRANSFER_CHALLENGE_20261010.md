# Rank-transfer handoff

Frozen rank-transfer experiment is complete and formally FAIL. See RANK_TRANSFER_CHALLENGE_RESULT_20261010.md and results/rank_transfer_20261010/result.json. JUN 0.628815 vs SACT 0.630900; difference -0.002085 CI [-0.005586,0.001312], 24/52 wins; top10 guardrail also fails. SH3 0.774384 vs raw/no-sequence 0.770513; difference +0.003871 CI [-0.003901,0.012476]. SH3 noninferiority PASS is not superiority. No diagnostic arm can replace the frozen primary after scores.

Operator novelty was rejected before scoring. Preserve all original and concurrent checkpoints and sealed holdout. Existing package a556093 remains unchanged. A new source-only calibration-design hypothesis requires its own pushed pre-scoring freeze and unchanged 19-label/52-query-position access.
