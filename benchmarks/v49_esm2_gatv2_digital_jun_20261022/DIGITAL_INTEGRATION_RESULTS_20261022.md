# ESM-2 + GATv2 + frozen V49: executable digital JUN family integration (2026-10-22)

## What actually ran

**Exploratory, complete CPU experiments, not a proven de novo protein design architecture.** This branch adds two newly trained, tiny GATv2 attention implementations that reuse frozen V49 mutation-response predictions and scores generated with official pretrained ESM-2 checkpoints. They operate on **mutations or related protein partners as graph nodes**, not the original spatial interface graph in `src/interface_esm/adapter.py`. The original ESM-2+interface-GATv2 model remains preserved, but was **not** invoked in these JUN experiments. No 3D target/binder interface geometry was fabricated.

Input: genuine public JUN/bZIP interaction assay; 52 partner contexts, 294 identical single-substitution identities; 12 visible target calibration mutation measurements and 282 held-out mutation-response labels per context. Official ESM-2 8M/150M zero-shot scores or 8M partner-sequence embeddings; trainable GATv2 uses source-partner labels and target calibration only. Only *after* prediction are held-out target responses consulted for score evaluation. Original protected final holdout remains sealed. Six frozen outer-fold splits preserved and per-context V49 scores checked exactly against frozen official result.

**Important distinction:** V49 is a function of *numerical source mutation-response tables*, not inherently a laboratory-only algorithm. Numerical tables could come from a computational oracle if measurements are matched across contexts; then the algorithm predicts the oracle's score, whose experimental relevance must be independently validated.

## Three attempted integration mechanisms

1. **Mutation-node graph:** GATv2 receives pretrained ESM-2 8M and 150M mutant substitution scores, mutation identities/positions, and measured target calibration residuals. Attention propagates residual information from 12 anchor mutations to the rest; fits source-only, with source-only blend selection. Script `evaluate_mutation_gatv2.py`, output `result.json`.
2. **ESM-2 distance inside V49:** official ESM-2 8M mean-residue embedding of each of 72 partner sequences (52 benchmark participants); source-only candidate selection compares edit distance, ESM-2 cosine distance, centered cosine and mixtures. Frozen V49 is exact fallback. Scripts `embed_partner_esm2.py`, `evaluate_partner_esm2_transfer.py`, output `partner_emb_transfer_result.json`.
3. **Partner-node graph:** train a small query-conditioned GATv2 on source-partner response panels and ESM-2 8M partner embeddings. For each unseen partner, query uses its sequence embedding and its 12 visible calibration mutations to weight measured source response profiles. A source-only validation set chooses blending weight with frozen V49, with predeclared +0.004 validation margin. Script `evaluate_partner_gatv2.py` and one output per actual distinct training seed.

These are **new experimental successors**, not a modification to the canonical `src/v49_ra_sact_reference.py`.

## Numerical evidence — held-out JUN partners

Primary metric: macro Spearman averaged across 52 contexts. Higher is better. Bootstrap CIs are unadjusted paired context bootstrap (10,000 repetitions), exploratory and not independent confirmation.

| Method | Macro Spearman | Difference vs V49 |
|---|---:|---:|
| Frozen V49 exactly replayed | **0.6309003079** | reference |
| Mutation-graph GATv2 + ESM-2 mutation scores + V49, source-only selected | 0.6303401810 | -0.0005601268; 95% CI [-0.00119524,+0.00002064] |
| Mutation-graph GATv2 full residual correction without protection | 0.6275879690 | -0.0033123389; CI [-0.00587741,-0.00101022] |
| V49 with source-selected ESM-2 partner distance | **0.6309003079** | exactly zero, source-only selector rejected ESM-2 change in all six folds |
| Partner-graph GATv2, actual seed **20261022**, guarded blend with V49 | 0.6316256948 | +0.0007253869; 95% CI [-0.00024408,+0.00183273] |
| Partner-graph GATv2, actual seed **20261023**, guarded blend with V49 | 0.6294950078 | -0.0014053001; CI [-0.00719057,+0.00269905] |
| Partner-graph GATv2, actual seed **20261024**, guarded blend with V49 | 0.6291639061 | -0.0017364018; CI [-0.00631187,+0.00087819] |

Partner-graph GATv2 alone also underperformed V49 in the first test (0.6201488455 vs 0.6309003079). Full ESM-2 embedding-distance replacement alone: 0.6222945618. The source-only selector always reverted to edit-distance V49.

**Repeatability decision:** No verified generalization improvement. Only 1/3 truly distinct partner-graph training seeds numerically exceeded frozen V49, all paired intervals include zero. The originally generated file `partner_gatv2_seed_20261023.json` inadvertently used the default seed **20261022** before the CLI `--seed` switch was added, so it is a duplicate rather than an independent replication. This archive includes only explicit truly distinct seed outputs `partner_gatv2_actual_seed_20261023.json` and `...20261024.json` alongside `partner_gatv2_seed_20261022.json`. Do not count the mislabeled historical duplicate as separate evidence. No test outcomes were used to choose a winning seed or retune the gate.

## What is verified

- Python syntax compilation and end-to-end execution of all three mechanisms.
- Four explicit graph integrity unit tests passed using standalone Python: GATv2 partner permutation invariance; nonzero finite GATv2 gradients; query-edge features invariant to arbitrary changes in all hidden target evaluation entries; mutation-anchor order invariance.
- Whole-assay public source file hashes: workbook `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`; partner sequences `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.
- Real official fair-esm 8M checkpoint used for partner representation generation, checksum and model provenance recorded in `partner_esm2_8m.json`. Partner embeddings cached in `partner_esm2_8m.npz` for reruns; no model weights committed.
- All held-out V49 per-context output matches the frozen V49 benchmark within strict floating-point tolerance.
- Original V49, GATv2 checkpoints, original Gate C negative report, concurrent project branches and original protected holdout have **not** been changed.

## How to rerun on WSL

Python environment requires numpy, torch, fair-esm; pandas/sklearn not needed for evaluations. A local copy of the pinned public JUN workbook must be given.

```bash
PYTHON=/path/to/venv/bin/python
B=benchmarks/v49_esm2_gatv2_digital_jun_20261022
$PYTHON $B/test_graph_integrity.py
$PYTHON $B/evaluate_mutation_gatv2.py --repo . --workbook /path/to/jun_data3.xlsx --out $B/result.json
$PYTHON $B/evaluate_partner_esm2_transfer.py --repo . --workbook /path/to/jun_data3.xlsx --embeddings $B/partner_esm2_8m.npz --out $B/partner_emb_transfer_result.json
for seed in 20261022 20261023 20261024; do
  $PYTHON $B/evaluate_partner_gatv2.py --repo . --workbook /path/to/jun_data3.xlsx --embeddings $B/partner_esm2_8m.npz --out $B/repeat-$seed.json --seed $seed
done
```

Source-only test details are in result JSONs and scripts. This is a retrospective **exploratory experiment** on the existing JUN development dataset, not a sealed or independent scientific discovery.

## Why this is not yet an improved de novo design pipeline

The original target-interface `CrossInterfaceAdapter` needs structures and geometric contact graphs, whereas the available JUN assays provide exhaustive matched mutation-response profiles and partner sequences. Existing PINDER structural-complex training benchmarks do not supply the V49 source-partner mutation-response matrix. Combining these across incompatible tasks would create scientifically meaningless numbers. **We therefore developed genuine digital mutation/partner-graph attention models, not an unvalidated fabricated interface pipeline.**

An end-to-end fair ESM-2+interface-GATv2+V49 test requires a new task-matched dataset with both spatial structure and comparable source-context numerical mutation responses, plus independent held-out biological endpoints. *A computer-generated mutation-response landscape could be used for software exploration, but scoring against the same computational oracle alone would not prove improved physical stability, real binding or de novo success.*

## Decision

A working three-component low-shot digital mutation-response prototype now exists. No reliable gain over frozen V49 has been demonstrated. Preserve the negative/neutral outcomes. Do not claim de novo protein accuracy benefits, an improvement in binder success, or universal family generalization. Next useful step is a genuinely new cross-family dataset with matched sequence/structure/response data and a prospective evaluation protocol, rather than repeatedly tuning on JUN held-out outcomes.
