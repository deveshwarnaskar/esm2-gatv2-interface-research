# JUN variant-selection audit — three independent random seeds (2026-10-22)

## Why this experiment exists

Prior ESM-2 + partner-graph GATv2 + frozen V49 tests checked mean Spearman over the JUN/bZIP mutation-response landscape. This audit asks a more practical but still limited question: when the model ranks the 282 **unmeasured mutations** for a withheld JUN partner, what fraction of the model's top-k candidates are among the experimentally highest-scoring k mutations in that same partner?

**Precision@k** = intersection of predicted top-k with experimentally observed top-k divided by k. Experimental outcomes were not used for model fitting, blending, or mutation selection. They are consulted only to score predictions. This endpoint is assay-response ranking, NOT physical stability, docking accuracy, binding affinity, or success of a new de novo-designed protein.

## Data and method

- Public source workbook hash `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`.
- Same 52 partner contexts, 294 matched mutation identities, 12 target calibration positions, 282 evaluation positions, six frozen partner folds.
- Same frozen V49 predictions; per-target scores checked against the archived official `jun_frozen_5000.json` within numeric tolerance.
- Official pretrained ESM-2 8M partner-sequence embeddings; source-only trained GATv2 partner attention and validation-selected convex blend with V49. **Not the original 3-D structural interface adapter.**
- Random seeds `20261022`, `20261023`, and `20261024` were actually passed to the CLI, and initial neural weights and source-context train/validation partitions changed. Do not treat the earlier mistakenly named `partner_gatv2_seed_20261023.json`, which used the default seed, as an independent run.
- The same top-5/10/20 retrospective ranking metric was added to an already investigated experimental pipeline. This is **exploratory/post-hoc** and has not been independently replicated on a separate family.

## Real measured results

Mean precision@k over 52 held-out partners (higher is better):

| Rank metric | V49 alone | Combined seed 20261022 | Combined seed 20261023 | Combined seed 20261024 |
|---|---:|---:|---:|---:|
| Precision@5 | **0.207692** | 0.219231 | 0.200000 | 0.192308 |
| Precision@10 | **0.294231** | 0.300000 | 0.294231 | 0.292308 |
| Precision@20 | **0.373077** | 0.378846 | 0.379808 | 0.371154 |
| Macro Spearman | **0.630900** | 0.631626 | 0.629495 | 0.629164 |

Random-choice expected precision@5/10/20 among 282 variants is about 5/282, 10/282, 20/282 respectively. These are not de novo benchmarks.

Paired 10,000-context-bootstrap exploratory 95% intervals for combined minus V49 top-5 precision:
- seed 20261022: +0.011538, CI [0, +0.026923].
- seed 20261023: -0.007692, CI [-0.046154, +0.026923].
- seed 20261024: -0.015385, CI [-0.042308, 0].

No stable top-k or Spearman improvement. The neural attention alone was also below V49 in prior companion results. **Do not present a seed-20261022 gain as scientific improvement or claim this integration already improves de novo design.**

## What's reproducible

- `evaluate_variant_selection.py` is based on the already executed `evaluate_partner_gatv2.py` and adds only ranking metrics/evaluation displays.
- `variant_utility_seed20261022.json`, `variant_utility_seed20261023.json`, `variant_utility_seed20261024.json` hold all six fold diagnostics and numeric outputs.
- Basic software integrity tests and frozen V49 exact-matching checks completed in the parent branch.
- Existing original PR #5/#6 negative results, frozen V49, original protected final holdout and other workers' research branches remain untouched.

## Interpretation and next decision

Using V49 on digital/computational input scores is **possible** because the algorithm consumes numeric response landscapes, not a laboratory-only data type. But it would then learn to emulate that simulator/oracle's output; its physical relevance and any design-quality gain require independent validation.

This study of partner-graph attention is not a 3-D interface-conditioned binder designer. For a meaningful original-objective evaluation, a **task-matched** dataset must supply sequence information, valid target–binder structure graphs for the original `src/interface_esm/adapter.py`, matched mutation-response source panels needed by V49, and independent evaluation labels. Four proper arms on the same held-out variants would be: ESM-2 alone; ESM-2 + original interface GATv2; ESM-2 + V49; integrated ESM-2 + interface GATv2 + V49. Further tuning repeatedly on JUN held-out outcomes would not be a reliable way to prove gains.
