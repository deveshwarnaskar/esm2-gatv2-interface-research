# V6 AbDesign measured single-target fallback

This directory begins with the outcome-stripped, score-blind AbDesign manifest used by the frozen V6 fallback. The source dataset itself is CC BY-NC 4.0 and is not redistributed here. All 658 mutations map to the 14 standardized wild-type refined complexes and 54 unique heavy-chain sites; assay outcome values are intentionally absent until blind model predictions are frozen.

See `docs/V6_SINGLE_TARGET_FALLBACK_FREEZE_20261007.md` and `docs/V6_ABDESIGN_BLIND_BASELINE_CHECKPOINT_20261007.md`.

Blind official full-backbone ProteinMPNN scoring subsequently completed for all 54 sites in both binder-only and full-complex contexts. `proteinmpnn_blind.json` contains model probabilities/scores only and was frozen before the assay table was joined for evaluation.

Frozen assay evaluation subsequently found no consistent primary rank-correlation gain from adding antigen context: equal-PDB mean Spearman was 0.1839 binder-only versus 0.1926 complex, while the paired per-PDB median change was -0.0363 (cluster-bootstrap CI -0.1582 to +0.1447); complex won 5/14 PDB panels and binder-only 9/14. See the result decision document for interpretation and limitations.
