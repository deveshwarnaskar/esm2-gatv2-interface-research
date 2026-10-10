# V36 raw-operator SH3 stress test — result — 2026-10-10

**Formal result: `EXACT_OPERATOR_SH3_STRESS_TEST_FAIL`. Novelty claim: NONE. Protected original final holdout: SEALED.**

Own branch: `research/independent-exact-sact-sh3-gate-20261010`. Freeze was committed and pushed at `0b5b89c5e4b1a74c242b48e6e82eeea410fd3792` before outer scoring. All inherited and concurrent results remain unchanged.

## Source and interpretation scope

The original untracked target TSV with SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30` could not be recovered. Strict byte-identical metadata replication remains **BLOCKED BEFORE SCORING**; this status is preserved and is not converted into a pass.

This separate stress test uses the **exact V36 raw-MSE operator** with independently pinned canonical UniProt records (committed TSV SHA-256 `3c2d8f59c9304b1821cd3b67ef7821fd80077ab68d4833531a2f7cff645ba7f3`). All eight gene/accession identities, canonical sequences and previously published partner lengths were verified. UniProt sequence versions/entry audits are committed, with last sequence updates between 1990 and 2008. The unknown original TSV bytes are not asserted equivalent.

Assay data: author repository `Landrylab/Dibyachintan_et_al_2024@f6fbf472f0a23708d8771f00e1d1e17a5247107a`, DOI [10.1038/s41467-025-56597-0](https://doi.org/10.1038/s41467-025-56597-0), BioProject PRJNA1079703. The eight downloaded Git blob hashes match the immutable public tree; individual SHA-256 hashes are committed. Native `dF` values, original float32-to-float64 conversion and the common 58-site cohort are unchanged.

Prior SH3 family results and the JUN controlled sequence gain were already known. This is a pre-scoring frozen new-operator calculation on a reused development family, not a fresh blinded confirmation.

## Complete metrics and partner-bootstrap intervals

20,000 paired resamples of the eight held-out partner identities, seed 20261010, percentile 95% CIs. All 52 site panels remain together within each sampled partner.

| Arm | Macro Spearman [95% CI] | Top-1 [95% CI] | Top-3 [95% CI] |
|---|---:|---:|---:|
| SACT_RAW | 0.769551 [0.708308, 0.822470] | 0.536058 [0.444712, 0.622596] | 0.774038 [0.692308, 0.836538] |
| MATCHED_NO_SEQUENCE | 0.770513 [0.708658, 0.824247] | 0.526442 [0.437500, 0.610577] | 0.774038 [0.692308, 0.836538] |
| SEQUENCE_ONLY | 0.756288 [0.694492, 0.808477] | 0.461538 [0.406250, 0.526442] | 0.747596 [0.675481, 0.800481] |
| SIMPLE_SELECTOR | 0.766110 [0.703070, 0.820066] | 0.514423 [0.430288, 0.576923] | 0.764423 [0.680288, 0.824519] |
| CONSENSUS | 0.757650 [0.695040, 0.810919] | 0.475962 [0.418269, 0.540865] | 0.745192 [0.668269, 0.798077] |

| SACT_RAW minus comparator | Mean Spearman increment | 95% CI | Partner wins |
|---|---:|---:|---:|
| MATCHED_NO_SEQUENCE | -0.000961538 | [-0.004693826, +0.001307355] | 6/8 |
| SEQUENCE_ONLY | +0.013263327 | [+0.004043944, +0.021959345] | 6/8 |
| SIMPLE_SELECTOR | +0.003441296 | [-0.002632212, +0.009092443] | 6/8 |
| CONSENSUS | +0.011901147 | [+0.002323718, +0.021626181] | 6/8 |

## Frozen gate

| Criterion | Result |
|---|---|
| absolute_positive_lower | PASS |
| superior_to_simple_lower | **FAIL** |
| at_least_5_of_8_simple_wins | PASS |
| sequence_selected_in_3_of_4 | PASS |
| matched_sequence_increment_positive_lower | **FAIL** |
| calibration_increment_positive_lower | PASS |
| baseline_reproduction | PASS |
| measured_disjoint_access | PASS |
| source_pins_verified | PASS |

Both exact V26 baseline macro reproductions pass. Positive beta is selected in 4/4 folds; SACT_RAW wins against SIMPLE_SELECTOR in 6/8 partners. Those checks cannot rescue the two failed CI gates: superiority to the strong simple selector, and positive incremental sequence contribution versus the otherwise identical raw-MSE calibration selector.

All full-model folds select tau=0.1; beta=2 in folds 0,2,3, beta=16 in fold 1. The matched sequence-free model selects tau=0.1 in every fold. Actual source/held partner identities, six excluded sites, 19 calibration mutation indices, 52 evaluation sites, all per-panel metrics and all inner rankings are stored in the machine-readable result.

## What this changes

- Raw calibration transfer is numerically competitive on SH3: 0.770513 for the matched sequence-free control, compared with 0.766110 for the original simple selector. This is descriptive, not a newly preregistered control-promotion claim.
- Adding full-protein sequence edit distance does not demonstrate a reproducible SH3 rank gain beyond that matched control: mean −0.000962, CI includes zero. Do not claim statistically established sequence harm or benefit.
- The controlled JUN sequence gain remains positive and untouched (+0.018094, CI [0.012327,0.024028], 40/52 partner wins), supporting a homologous-partner development result.
- The sequence-plus-calibration conjunction has not passed the frozen cross-family superiority gate. Inner selection of a nonzero sequence term is insufficient evidence of outer generalization.
- No standard collaborative-filtering/neighbor-transfer collision has been removed, no worldwide mechanism novelty established, and no de-novo binder experimental success demonstrated.

## Completed package and validation

Reusable raw-operator implementation: `src/interface_esm/sequence_anchored_transfer.py`. This accepts target calibration values only and returns score predictions plus normalized sibling weights. Direct unit tests match the literal V36 predictor exactly; other tests verify centering behavior, support access, sequence ablation, normalization and invalid input rejection.

Runnable source-pinned experiment and source-fetch script: `research/exact_sact_sh3_20261010/`. The README gives installation, reproduction and API instructions. A research model card states the input requirements, data geometry, failed gates and claim limits.

Focused tests: **14 passed**. Full inherited repository suite: **250 passed, 3 existing external-data/checkpoint opt-in skips**. Full logs are committed. No V19 model fit/confirmation, ESM embedding, ProteinMPNN run, protected holdout evaluation, or post-score parameter change was performed.

## Next decision

Stop promoting a universal sequence-prior architecture from these development results. Use this complete package to review the bounded JUN finding and accumulated negative controls. A new independent dataset would require qualification and a new score-blind freeze; neither the original holdout nor these failed gates should be used to rescue the method.
