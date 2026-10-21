# External Protein-Language-Model Benchmark — 21 October 2026

## Status

**Completed, exploratory CPU study.** This is a new comparison after reviewing the published V49 JUN/bZIP outcome, not a preregistered independent prospective replication. It is not part of the frozen V49 scientific evidence. No original protected final holdout was accessed. The frozen V49 candidate and all existing research branches remain unchanged.

## Inputs and access

- Original assay: publicly published JUN/bZIP construct, 62 amino acids; 294 matched single substitutions at 29 positions, measured in 52 related partner contexts.
- Frozen 6-fold target-context split and 12 source-selected calibration substitutions per new partner, 282 disjoint evaluation substitutions.
- Full public JUN workbook SHA256: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`.
- Source table SHA256: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.
- Assayed JUN construct sequence SHA256: `509c41d5a617f805275e75081aadd026a4ffccacbe1ca8e0ef3093a1cbbf8d60`.
- Frozen V49 method used exactly as released; all 6 gates chose the sequence-aware SACT branch with 5,000 Mantel permutations. V49 score: **0.6309003079 macro Spearman**; ACST: **0.6152611202**.
- Model outputs computed using CPU only in Ubuntu 24.04, without GitHub Actions, Kaggle, or a GPU.
- Pretrained models were scored by masked-marginal substitution logit difference `logit(mutant) − logit(wildtype)` at each position in the unmutated 62-residue assayed construct. Scores are the **same for every partner context**, because these models do not receive partner identities in this comparison.

## External pretrained zero-shot comparison (unequal experimental information)

| Method | Macro Spearman |
|---|---:|
| V49 RA-SACT (sources plus 12 target calibrations) | **0.6309003** |
| ESM-2 8M (sequence-only, zero-shot) | 0.4779240 |
| ESM-2 35M (sequence-only, zero-shot) | 0.4814091 |
| ESM-2 150M (sequence-only, zero-shot) | 0.4347366 |

All 52 contexts have a higher Spearman for V49 than these zero-shot sequence-only scores. **Do not call this a comparable-data-budget superiority result.** The ESM-2 models have no experimental source landscapes or target calibration measurements.

## ESM-2-assisted calibrated transfer (matched experimental access)

New *exploratory*, non-published external-model-assisted baseline: take the training-only-selected experimental ACST predictor, augment it with a single ESM-2 mutation-score residual term, and fit that term's coefficient using only the same 12 target calibration outcomes. Choose the penalty `lambda ∈ {0, 0.1, 1, 10, 100, 1000}` by source-context inner validation. **No outer target evaluation labels are used in candidate fitting/selection.**

| Method | JUN macro Spearman | V49 minus method (context bootstrap 95% CI) |
|---|---:|---|
| V49 RA-SACT | **0.6309003** | reference |
| ACST + ESM-2 150M | 0.6155581 | +0.0153422 [0.0080316, 0.0236264] |
| ACST + ESM-2 35M | 0.6154355 | +0.0154648 [0.0080594, 0.0237831] |
| ACST + ESM-2 8M | 0.6153889 | +0.0155114 [0.0081232, 0.0238605] |
| Original ACST | 0.6152611 | +0.0156392 [0.0081987, 0.0239652] |

- These *custom* ESM-2-assisted baselines receive the same experimental sources and target calibration labels as V49, **plus pretrained LM scores**.
- This controls experimental-label access but not representation/model class, compute, or design exploration. It is **not** a faithful reimplementation of a published ProteinNPT, METALIC, PRIMO, or ESMC workflow.
- Assisted ESM-2 only marginally improves ACST (best: +0.0002969 for 150M); its improvement is uncertain. V49 is higher on this one family.
- The V49 sequence-aware gate does **not** add benefit on JUN versus always-on SACT, because all six JUN folds select SACT. Distinct value for V49's protective gate is from the older SH3/cyclin results.
- Source-only penalty selection is valid with respect to outer target labels, but the **choice to conduct this benchmark was post-hoc**. No confirmatory publication novelty/performance claim should rest on it alone.

## Provenance and reproducibility

| Model | Hugging Face repository | Pinned revision |
|---|---|---|
| ESM-2 8M | `facebook/esm2_t6_8M_UR50D` | `c731040fcd8d73dceaa04b0a8e6329b345b0f5df` |
| ESM-2 35M | `facebook/esm2_t12_35M_UR50D` | `6fbf070e65b0b7291e7bbcd451118c216cff79d8` |
| ESM-2 150M | `facebook/esm2_t30_150M_UR50D` | `a695f6045e2e32885fa60af20c13cb35398ce30c` |

Python 3.12; CPU PyTorch 2.5.1+cpu; Transformers 4.57.6; original experiment metric Spearman correlation; bootstrap over 52 held-out partner contexts (10,000 deterministic repetitions in the new comparison).

Source scripts:
- `compare_v49_jun.py`: frozen JUN V49 replay and simple baseline comparisons.
- `prepare_jun_public.py`: extract input sequence and mutation keys using the original archived parser, verifying public hashes.
- `score_plm_zero_shot.py`: pretrained masked-marginal ESM-2 inference and hash/provenance.
- `evaluate_zero_shot.py`: evaluate zero-shot predictions using the frozen mask.
- `evaluate_lm_assisted.py`: source-only-selected ACST + LM correction, same calibration budget.

Raw metrics and per-context outcomes are stored in the JSON/CSV files. Download public input using the URL and SHA specified in the frozen V49 final integrity workflow; the large workbook is deliberately not copied into this benchmark packet.

## ESMC and future competition

**ESMC WAS NOT RUN**: Biohub's public ESM Atlas supports metadata/lookups, but the current local ESMC software stack demanded newer PyTorch and GPU-oriented dependencies unsuitable for this limited-memory WSL environment. Do not report any ESMC accuracy. A separate, adequately resourced inference run or managed ESMC API with suitable authorized credentials is required. Similarly, no head-to-head reproductions of ProteinNPT, METALIC, PRIMO, or FSFP have been completed.

## Integrity

This benchmark only reads the canonical V49 data and scientific implementation; it does not edit, re-fit, or overwrite the frozen candidate. No GitHub Actions jobs or Kaggle sessions were used. Raw public data and model weights are not included in the lightweight report archive.

## New: Actual ESMC-300M comparison — completed 21 October 2026

**Checkpoints genuinely executed:** `biohub/ESMC-300M`, Hugging Face revision `a59b831785f907e96e6a246b1d142bfb76df31ee`. The supplied reference scoring script ran 29 masked-residue forward passes on the exact **62-residue assayed JUN/bZIP construct**, yielding scores for the 294 frozen substitutions. The 52 held-out contexts and their mutation evaluation masks are the same as the frozen V49 replay. No fitting to held-out labels, no protected holdout, no Kaggle, no GitHub Actions.

| Method | JUN macro Spearman | V49 minus method |
|---|---:|---:|
| V49 RA-SACT (source landscapes + 12 target calibrations) | **0.6309003079** | — |
| ACST + ESMC-300M mutation-score residual, source-only tuned, 12 target calibrations | 0.6152938131 | +0.0156064948 |
| ACST experimental baseline | 0.6152611202 | +0.0156391877 |
| ESMC-300M masked-marginal scores, zero-shot | 0.3178461967 | +0.3130541111 |

- **Paired context-bootstrap V49 minus ESMC-assisted:** 95% interval **[+0.0081752486,+0.0239128355]**, 34/52 partner-context wins.
- **ESMC-assisted minus ACST:** +0.0000326929, 95% interval [-0.0000204066,+0.0000904848]. The small benefit is inconclusive.
- All six folds of the ESMC-assisted custom baseline selected a strong residual penalty (lambda 1000), so the ESMC correction was effectively downweighted. The assist model is **not** the official fully tuned ESMC supervised/few-shot method.
- **Unequal information baseline:** zero-shot ESMC sees the mutant protein sequence only. Its 0.3178 score cannot be called a fair comparison against an assay-conditioned predictor.
- **More comparable experimental-data baseline:** the ACST+ESMC predictor receives the same source landscapes and 12 target calibration mutation measurements as V49, and uses training/source-only selection. This addresses label-access comparability, not architecture/optimization equivalence.
- **Important runtime caveat:** local ESM package `esm==3.4.1.post1` currently declares `torch>=2.11`, but this resource-constrained exploratory run used `torch==2.5.1+cpu` with Transformers `4.57.6`. We verified the official model checkpoint revision, that the model loaded and forward passes completed, token identities/positions, finite logged outputs and prediction digests. We have **not** independently demonstrated numerical parity with the officially supported PyTorch version. Treat this as an exploratory result until repeated on a fully compatible environment.
- **Post-hoc caveat:** the frozen V49 JUN results were already known when the external baseline was chosen. Bootstrap intervals apply to a fixed comparison, but cannot remove experiment-selection bias.
- **Out-of-family/generalization caveat:** this new head-to-head only concerns JUN/bZIP. It does not prove V49 universally exceeds ESMC or any other external language model.

ESMC artifacts:
- `esmc-300m/esmc-300m_zero_shot.csv`: original 294 predicted substitution scores.
- `esmc-300m/esmc-300m_provenance.json`: checkpoint SHA, CPU software version, input/output hashes and zero-shot score semantics.
- `esmc-300m/esmc-300m_vs_v49.json`: frozen context-wise zero-shot external comparison, bootstrap.
- `esmc-300m/esmc-300m_assisted_vs_v49.json`: source-only selected ACST+ESMC comparison on the equal experimental-calibration budget.
- `esmc-300m/site_llr_partial.json`: 29 residue-level ESMC logits relative to the original residue, allowing checkpoint inspection/replay.

All files are on the isolated `research/v49-external-plm-benchmark-20261021` branch. The canonical frozen V49 code and held-out data were not changed.

## Supported PyTorch 2.11 CPU numerical cross-check (completed)

The initial ESMC experiment ran successfully but used Torch 2.5.1+cpu, outside the `esm==3.4.1.post1` declared Torch compatibility. To resolve this, we upgraded the **isolated benchmark environment only** to `torch==2.11.0+cpu`, loaded the same official checkpoint revision, recomputed all 29 masked sites and 294 mutant scores, and reevaluated the fixed JUN folds with no target-label training changes.

Results from `esmc-300m-torch211/parity_result.json`:
- 294 exact mutant identities matched; maximum absolute logit-difference-score discrepancy between Torch 2.5 and 2.11: **2.861023e-05**; mean absolute discrepancy **5.181954e-06**.
- **Zero-shot macro Spearman:** 0.3178461967244557 with both runtimes, exact agreement at reported precision.
- **ACST + ESMC 300M calibrated macro Spearman:** 0.6152938130535258 with both runtimes, exact agreement.
- Checkpoint revision and 62-residue construct SHA were unchanged.
- The supported-Torch inference completed on CPU in ~50 seconds and generated separately hashed outputs.
- This is a **numerical-version cross-check**, not an out-of-family biological replication; residual limitations (one previously studied JUN assay family, custom ESMC-assisted baseline rather than published optimized few-shot protocol, and post-hoc baseline selection) still apply.

The new supported-Torch ESMC artifacts and the exact model-score parity comparison script are stored under `esmc-300m-torch211/`, `run_esmc_parity.sh` and `compare_esmc_parity.py`. The original Torch 2.5 results remain archived for transparency.

