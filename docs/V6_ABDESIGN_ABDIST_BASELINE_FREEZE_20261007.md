# V6 AbDesign AbDist sequence-only baseline freeze — 2026-10-07

**Status: FROZEN BEFORE AbDist assay-performance evaluation. Novelty claim: NONE.**

This is the predeclared sequence-only assay-trained control for the already frozen V6 AbDesign fallback. It does not reopen the failed paired target-condition gate, V5 docking, PR #5/#6, the exposed validation split, or the original final holdout.

## Frozen source and cohort

Use exactly the 658 AbDesign rows and row keys already frozen in `results/v6_abdesign_proteinmpnn_fallback_20261007/blind_manifest.json`, with the same 14 PDB panels and 13 exact antigen-sequence clusters. Source archive/table hashes and endpoint semantics remain those in `V6_SINGLE_TARGET_FALLBACK_FREEZE_20261007.md`. Outcome is `Y = log(elisa_mut_to_wt_ratio)` and is not renamed Kd or ΔΔG.

AbDist source is pinned to commit `59846f10c464284a8b09016425ccebb6435122f8`; `abdist/abdist.py` SHA256 is `9b7016336e646eb8d96293f253b08af0ad162d5f07cbd864ffb4ef1916086cf0`. Use its local mutation-centered sequence fragments and Levenshtein distance semantics.

## Leakage control and model class

AbDist is supervised by assay values, unlike zero-shot ProteinMPNN. Therefore its primary evaluation uses **outer leave-one-antigen-sequence-cluster-out** prediction over the 13 frozen antigen clusters. No assay outcome from the held-out antigen cluster may influence its neighbors, hyperparameters, or predictions.

For each row, reconstruct the WT heavy-chain sequence by reverting the frozen assayed mutant at `heavy_sequence_index_zero_based` to the manifest WT residue; require all rows within a PDB to reconstruct the same WT heavy sequence. The query sequence is then that WT sequence with exactly the assayed substitution. `mutation_sites` contains only that frozen zero-based site. No antigen sequence or structure enters AbDist.

## Frozen nested-CV hyperparameters

Within each outer training set only, select hyperparameters by nested leave-one-training-antigen-cluster-out validation. Grid:

- fragment radius `r ∈ {1,2,3,4,5,6,7,8}`;
- neighbor count `k ∈ {1,2,3,5,10,20,40}`.

For each `(r,k)`, predict each inner held-out cluster from all remaining outer-training clusters and score the equal-PDB mean Spearman correlation with `Y`. Choose the pair with highest finite score. Deterministic ties are broken by smaller radius, then smaller `k`. If `k` exceeds available training rows, use all available training rows and record the effective count. No outer-held-out outcome is used to choose `(r,k)`.

Fragment extraction follows pinned AbDist: centered length `2r+1`, clipped at termini and padded with `-`; distance is Levenshtein. Prediction is the unweighted arithmetic mean `Y` among the `k` nearest eligible training rows. Distance ties at the kth boundary are resolved deterministically by ascending frozen `source_index`; no outcome-based tie breaking.

## Frozen metrics

Evaluate all 658 outer predictions using the same row join and metric definitions as `V6_ABDESIGN_FALLBACK_EVALUATION_PROTOCOL_20261007.md`: per-PDB Spearman (primary), Pearson, direction accuracy, and top-decile beneficial enrichment; equal-PDB aggregation; 10,000 deterministic bootstrap resamples over the same 13 antigen clusters with NumPy `default_rng(49317)`.

Also report descriptive paired per-PDB Spearman differences versus the already frozen binder-only and full-complex ProteinMPNN results. These comparisons are not equal-information contests because AbDist sees training assay labels whereas ProteinMPNN does not.

## Interpretation boundaries

All 14 AbDesign systems remain protected-family tainted under V6. This baseline cannot establish independent-family generalization or architecture novelty. A strong result would show that local sequence similarity plus assay labels is a useful benchmark; a weak result is preserved unchanged. It does not authorize IQDI/APUIF/CIGAT or a new target-conditioned model.

**FACTS:** cohort, clusters, endpoint and ProteinMPNN predictions were frozen before this AbDist performance evaluation.

**HYPOTHESIS:** assay-trained local sequence similarity may rank held-out-antigen-cluster mutation outcomes and provides a useful sequence-only control.

**NOVELTY CLAIMS:** NONE.
