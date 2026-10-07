# V6 AbDesign measured single-target fallback

This directory begins with the outcome-stripped, score-blind AbDesign manifest used by the frozen V6 fallback. The source dataset itself is CC BY-NC 4.0 and is not redistributed here. All 658 mutations map to the 14 standardized wild-type refined complexes and 54 unique heavy-chain sites; assay outcome values are intentionally absent until blind model predictions are frozen.

See `docs/V6_SINGLE_TARGET_FALLBACK_FREEZE_20261007.md` and `docs/V6_ABDESIGN_BLIND_BASELINE_CHECKPOINT_20261007.md`.

Blind official full-backbone ProteinMPNN scoring subsequently completed for all 54 sites in both binder-only and full-complex contexts. `proteinmpnn_blind.json` contains model probabilities/scores only and was frozen before the assay table was joined for evaluation.
