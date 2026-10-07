# V6 AbDesign fallback evaluation protocol — frozen 2026-10-07

**Status: frozen before joining blind ProteinMPNN predictions to AbDesign assay outcomes. Novelty claim: NONE.** The cohort, structures, mutation masks and official ProteinMPNN scoring implementation are already frozen in `V6_SINGLE_TARGET_FALLBACK_FREEZE_20261007.md` and `V6_ABDESIGN_BLIND_BASELINE_CHECKPOINT_20261007.md`. This document only resolves deterministic metric details that were not fully specified there.

## Outcome and row join

Join predictions to the pinned 658-row AbDesign table only by the committed `source_index` plus the precomputed `row_key`; require all 658 keys exactly once and no extras. The measured variable is

`Y = log(elisa_mut_to_wt_ratio)`.

The source value must parse as finite and strictly positive before taking a logarithm. Any zero, negative, missing or nonfinite source value is a **measurement-schema failure** and remains in a failure table; it is never clipped, pseudocounted or silently dropped. ELISA ratio is a source-specific functional measurement and is not renamed Kd, ΔΔG or direct affinity.

For each row and information set `m ∈ {binder, complex}`, the already frozen model score is

`S_m = log P_m(mut_i | WT fixed context) - log P_m(WT_i | WT fixed context)`.

The context increment `S_complex - S_binder` is descriptive only and is not treated as a learned interaction effect.

## Per-PDB metrics

All 14 PDB panels are reported, including negative, tied and undefined cases. No PDB or row is selected from these values.

1. **Primary:** Spearman rank correlation between `S_m` and `Y`, separately for binder-only and complex ProteinMPNN. If either vector is constant or the statistic is otherwise undefined, record `null` with the reason; do not impute zero.
2. **Secondary Pearson:** ordinary Pearson correlation between `S_m` and `Y`, with the same undefined handling.
3. **Direction accuracy:** exclude only exact source-neutral rows where `Y == 0` (ratio exactly 1). For the remainder, a prediction is correct iff `sign(S_m) == sign(Y)`. An exact model score of zero therefore does not count as correct for a non-neutral assay result. Report the number of model-score ties explicitly.
4. **Top-decile beneficial enrichment:** rank rows within each PDB by descending `S_m`; set `k = max(1, ceil(0.10*n))`. To avoid arbitrary tie breaking, include every row whose score is at least the k-th ranked score, so the selected set may exceed `k`. A row is beneficial iff `Y > 0`. Report selected count, selected beneficial fraction, whole-PDB beneficial fraction and enrichment ratio `selected_fraction / whole_fraction`; if the whole-PDB beneficial fraction is zero, enrichment is `null` rather than infinite.

No threshold is tuned from the observed assay values.

## Aggregate summaries and uncertainty

The descriptive point estimate for each correlation metric is the **equal-PDB mean over PDBs for which that metric is defined**, with the defined/undefined count reported. Direction accuracy and enrichment are also summarized as equal-PDB means of their per-PDB values rather than pooled mutation-row statistics.

The paired complex-versus-binder primary comparison is calculated at PDB level as

`Δρ_pdb = ρ_complex,pdb - ρ_binder,pdb`

for PDBs where both correlations are defined. Report all 14 component values, the median of the defined `Δρ_pdb` values, and the equal-PDB mean as a secondary descriptor.

For uncertainty, use the **13 exact antigen-sequence clusters** already encoded by antigen sequence SHA256 in the blind manifest. With NumPy `default_rng(49317)`, perform 10,000 cluster bootstrap replicates. Each replicate samples 13 cluster IDs with replacement; every sampled cluster contributes all PDB-level statistics belonging to that cluster, and repeated cluster draws repeat that complete cluster. Within a replicate, use equal weight per contributed PDB. For each arm report the 2.5th and 97.5th percentiles of the replicate mean Spearman and mean Pearson when defined. For the paired comparison report the percentile interval of the replicate median `Δρ_pdb`. Undefined PDB statistics remain undefined and are omitted only from the statistic they cannot mathematically support; their identities/counts remain reported. A replicate with no defined value for a statistic is recorded as null and excluded from that statistic's percentile calculation with the excluded-replicate count reported.

These intervals are cluster-bootstrap descriptive intervals, not evidence of independent-family generalization: all 14 AbDesign systems are protected-family tainted under V6.

## Interpretation boundary

A complex ProteinMPNN win would show that antigen context can improve this standard inverse folder's ranking on this pinned measured ELISA benchmark. It would **not** demonstrate novelty, quality-disentangled interaction learning, direct affinity prediction, independent-family generalization or successful sequence design in wet lab. A tie or binder-only win is preserved unchanged. Native sequence likelihood, structural confidence and measured ELISA behavior remain separate outcomes.

**NOVELTY CLAIMS: NONE.**
