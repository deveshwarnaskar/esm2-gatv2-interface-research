# External few-shot comparator audit — 21 October 2026

## Task and decision boundary

Canonical V49 RA-SACT uses source partner mutation-response landscapes and 12 measured responses on a new interaction partner to predict the remaining 282 JUN substitutions. We do not open the sealed original project holdout. All new comparisons are post-hoc exploratory analyses on the already studied JUN/bZIP family; they are not prospective publication claims.

## Official source audit

| Published family | Official reference | Pinned source / weights | Feasibility and task comparability |
| --- | --- | --- | --- |
| ProteinNPT non-parametric Transformer | https://github.com/OATML-Markslab/ProteinNPT | commit `ba50f15671870039aff8cff97081073dfcc73eb2` | Full ProteinNPT on a new assay requires assay-specific training with its model/data pipeline. Authors document 8.2 GB expanded data and >10 GB extra checkpoints. No ready-made complete JUN/bZIP 52-partner benchmark checkpoint is provided by the repository readme. **Not claimed run.** |
| ProteinNPT's OHE + zero-shot covariate linear baseline | Same paper/source, `proteinnpt/baselines/model_configs/OHE_ESM1v_final.json` | Same commit | Source documents one-hot encoding, optional zero-shot covariate and linear target head. We implemented a **custom source-aware ridge-transfer adaptation**, because the published standard per-assay training and variant-random fold cannot directly replace 52 partner-held-out V49 folds. It is not the full ProteinNPT Transformer or published official checkpoint. |
| METALIC meta in-context learning | https://github.com/instadeepai/metalic | source commit `f066a1e02c0f16b84fca19053213506f12c7c5eb`; official seed-46 checkpoint from `InstaDeepAI/metalic`, file SHA256 `b358d266e1eaf544cfd418f6f2e271c38ae0c5af7da5f29a59967fade41c6558` | Recovered **real pretrained model and strict state_dict match** (263 checkpoint tensors). Training used 113 ProteinGym DMS landscapes. Running the authors' forward pass on 12 observed JUN mutants and 282 held-out variants; in-context-only (no test-time fine-tuning), author query chunk=100. This consumes fewer measured source-partner landscapes than V49; not a complete matched-information comparison. |
| METALIC official test-time fine-tuning | Same official checkpoint | default `num_finetune_at_eval:100` in `config/surrogate/metanpt.yaml` | Not yet run; 100 optimization steps per new context, expensive and different access to source landscapes. |
| ESMC-300M | https://huggingface.co/biohub/ESMC-300M | official checkpoint revision `a59b831785f907e96e6a246b1d142bfb76df31ee` | Genuine scores and calibrated baseline already completed and independently repeated with supported CPU PyTorch 2.11. |

## Already completed matched-label published-style OHE/ridge adaptation

With the same 52 context folds and 12 target calibration labels, and source-only tuning of the penalty / OHE-vs-OHE+ESMC variant:

- V49: **0.6309003078546662** macro Spearman.
- Exploratory OHE + source transfer ridge: **0.6152192172936236**.
- ACST: **0.6152611201673314**.
- V49 minus OHE adaptation: **+0.015681090561042516**, context-bootstrap 95% CI **[+0.008236828950044071, +0.0240166125099175]**.
- Comparison is not evidence that our method defeats the original ProteinNPT Transformer.

## Scientific caveats

- V49 uses experiment-specific **partner-conditioned** source data. Sequence-only predictors of mutated JUN alone lack the varying partner identity; supplying only target calibration does not reproduce their full relational information budget.
- A ProteinGym assay is often one protein/mutational landscape, whereas JUN has one mutable protein across 52 partner-specific landscapes.
- Published external model checkpoints may have seen related sequence families in pretraining, which is not the same as leaked supervised evaluation outcomes. Explicit audit required before worldwide novelty/generalization claims.
- Avoid fitting target calibration labels with any held-out variant responses. All source-only hyperparameters must be chosen before each held-out target is scored. The 12 mutation anchors are source-derived and disjoint from evaluation.
- Report negative results, software blockers, and runtime constraints; do not invent accuracy for missing baselines.

## Inputs

- Full JUN experimental workbook SHA256: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`.
- Partner sequence table SHA256: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.
- Protected final holdout: SEALED. No GitHub Actions/Kaggle use.
