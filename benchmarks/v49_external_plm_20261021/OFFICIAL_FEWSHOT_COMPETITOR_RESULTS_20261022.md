# Published few-shot comparator audit and new experimental results
*Compiled 22 October 2026 from local Ubuntu 24.04 outputs.*

## What was run

Official external source: `https://github.com/instadeepai/metalic`, pinned source commit `f066a1e02c0f16b84fca19053213506f12c7c5eb`.
Real author-released pretrained METALIC `single_zeroshot/checkpoint_seed_46.pt` from `InstaDeepAI/metalic`, SHA-256 `b358d266e1eaf544cfd418f6f2e271c38ae0c5af7da5f29a59967fade41c6558`.
Loaded the author's `ProteinNPTMetaSurrogate` with strict state_dict match. Used the frozen 50,000-training-step checkpoint, `num_finetune_at_eval=0`, query group 100 consistent with author default, CPU PyTorch 2.5.1, and authors' existing ESM-2 8M embedding path. Embedded real single-mutant experimental construct sequences and invoked the authors' `forward` method on target calibration and held-out query tensors. No mutation outcome from held-out evaluation queries was used as input. Precomputed mutant embeddings were shared across targets, with no model parameter changes.

### Result A: JUN/bZIP (previously studied V49 family)

- 52 partner contexts; 294 matched single-mutant JUN/bZIP variants; 12 calibration mutations and 282 held-out mutations per context.
- Frozen experimental inputs and their original checksums verified.
- **V49: 0.6309003078546662** mean Spearman.
- **Official frozen METALIC in-context-only: 0.3128504417073211** mean Spearman.
- V49 minus METALIC: **+0.318049866147345**, bootstrap over 52 contexts 95% interval **[+0.2759175731770235, +0.3607949192454108]**.
- V49 better than this configuration in 52 of 52 contexts.
- Raw results: `metalic_official_icl_chunk100/result.json` and `result_partial.json`.

### Result B: MYO3 SH3 (distinct previously studied protein family)

- Public 8-target functional interaction DMS, 58 position panels x19 non-wildtype mutants, exact original data-file SHA-256 checks matched all eight sources.
- Preserved four original target-separated folds; verified the frozen source-only site-selection order exactly.
- **19 target calibration mutant measurements** at the first selected site; evaluate **52 disjoint sites x19 mutants (988)** per target. Metric: mean of Spearman correlations within each 19-mutant panel, averaging across 52 sites then 8 partner contexts. This metric is **not numerically comparable with the JUN pooled-rank Spearman**.
- **Archived V49 SH3 fallback result: 0.7661099865047233** macro within-panel Spearman.
- **Official frozen METALIC in-context-only: 0.3939946018893387** macro within-panel Spearman.
- V49 fallback minus METALIC: **+0.37211538461538457**, partner-bootstrap 95% interval **[+0.34628447621457487, +0.39595563427800273]**.
- Archived V49 fallback higher than this METALIC configuration in 8 of 8 partner contexts.

| SH3 partner | Frozen METALIC ICL | Archived V49 SH3 fallback |
|---|---:|---:|
| Aim21 | 0.43121 | 0.86029 |
| Arc18 | 0.45597 | 0.85162 |
| Bbc1 | 0.42540 | 0.81032 |
| Bzz1 | 0.22706 | 0.58161 |
| Lsb3 | 0.40057 | 0.70192 |
| Osh2 | 0.38617 | 0.73691 |
| Pan1 | 0.39480 | 0.77281 |
| Srv2 | 0.43077 | 0.81339 |

Raw results: `metalic_sh3_icl_chunk100/result.json`, `result_partial.json`. Reproduction: `run_official_metalic_sh3.py`.

## Additional published baseline-family test

Exploratory ProteinNPT-published **one-hot encoding + linear/ridge and optional ESMC covariate family adaptation**, fitted with the V49 source landscapes and same 12 target calibration mutations on JUN. Settings were picked with source-only inner validation. This is **not** the actual ProteinNPT NPT Transformer architecture and must never be cited as a full ProteinNPT comparison.

- V49: 0.6309003078546662
- Custom source-transfer OHE/ridge: 0.6152192172936236
- Matched ACST: 0.6152611201673314
- V49 minus OHE/ridge: +0.015681090561042516, bootstrap 95% interval [+0.008236828950044071,+0.0240166125099175].
- Outputs: `ohe_ridge_published_style.json`; script: `evaluate_ohe_published_style.py`.

## Non-negotiable caveats

1. **This is NOT a balanced head-to-head of the full published methods.** Frozen METALIC received new-target calibration measurements (12 for JUN; 19 SH3), but no complete source-partner mutation landscapes. V49 explicitly consumes related experimental landscapes. METALIC's official 100-step test-time fine-tuning was **not** performed, so this is the authors' released frozen in-context-only mode and cannot stand for the full publication's best reported variant.
2. The separate SH3 family had been studied during V49 development; it is **not a new prospective sealed holdout**. The protected original final holdout remains sealed.
3. A post-hoc comparison on previously analyzed outcomes cannot by itself prove general superiority, novelty, publication acceptance, or increased activity on unseen biological systems.
4. ProteinNPT's full non-parametric Transformer assay-specific training and METALIC test-time fine-tuning are still outstanding. The public ProteinNPT repository is pinned at `ba50f15671870039aff8cff97081073dfcc73eb2`; the exact target/partner-heldout experimental format requires a careful adapter and an explicitly declared data-access budget.
5. Comparisons within JUN and within SH3 are meaningful separately. Their Spearman scores are computed using **different aggregation schemes** and should not be pooled across families.
6. METALIC's 100-query in-context attention grouping is a model configuration choice; changing it can change prediction outputs. We used chunk 100 consistently throughout the reported full runs. Precomputed embeddings are not included in GitHub because they are reconstructible and ~86 MB for SH3.
7. The canonical V49 source, prior negative results, and sealed holdout were not altered. No GitHub Actions or Kaggle GPU resources consumed.

## Reproducibility and exact files

- Official-model code adapter: `run_official_metalic_jun.py`, `run_official_metalic_sh3.py`.
- Real-model scores and training/calibration provenance: `metalic_official_icl_chunk100/result.json`, `metalic_sh3_icl_chunk100/result.json`.
- Per-context and SH3 panel-level metrics: the corresponding `result_partial.json` files.
- Public raw JUN/SH3 data and original official METALIC checkpoint remain on D: locally; verify frozen SHA checks before replaying.
- Baseline audit: `OFFICIAL_PUBLISHED_COMPARATOR_AUDIT_20261021.md`.

**Interpretation:** We now have verified external-model results in two protein systems, with an encouraging outcome for V49 against this *limited* but genuine pretrained METALIC mode. The claim that V49 outperforms the full state-of-the-art few-shot methods on the same information budget **remains unproven**.
