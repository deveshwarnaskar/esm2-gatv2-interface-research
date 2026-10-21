# Feasibility checkpoint: ESM-2 + V49, and the missing GATv2 joint endpoint (2026-10-22)

## Scope

This **exploratory** benchmark answers a narrow question on real public data: can the already-frozen V49 prediction be combined with actual pretrained ESM-2 masked-marginal mutant scores without access to target held-out outcomes? The answer is **yes, mechanically**; the tested combinations **do not establish a useful accuracy improvement**.

This run is **not** an ESM-2 + GATv2 + V49 three-way architecture experiment. No GATv2 model was invoked. There is not yet an input-validated cohort simultaneously containing (1) the source/target mutation-response panels needed by V49, (2) target-binder structures and aligned interface graphs needed by the trained `InterfaceESM/CrossInterfaceAdapter`, and (3) a held-out binding/design-quality endpoint. The legacy PINDER masked-residue cohort and the JUN response dataset are different tasks. No geometry was fabricated.

## Inputs and protocol

- Public 62-AA JUN/bZIP assay; 52 partner contexts, 294 mutation identities, 12 source-selected target calibration values, 282 unseen target mutation outcomes/context.
- Public workbook SHA256: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`. Partner table SHA256: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.
- Reuse the **unchanged frozen V49 policy**, six outer-fold splits, 5,000-permutation source-only gate, source-only selected expert and anchors. Each of 52 replayed V49 per-context Spearman scores must exactly match the frozen record to within 1e-10.
- ESM-2 8M and 150M scores: genuine pretrained model inference from the previous benchmark, each sequence-only mutation score shared across partner contexts, no experimental labels used for ESM-2 inference.
- For each target context and ESM-2 model, fit one coefficient on **only the 12 already-revealed target calibration mutations** to correct the V49 predictions. Apply to disjoint 282 outcomes. Ridge coefficient has explicitly reported fixed penalties 10, 100, 1,000; all six model/penalty combinations are shown, no test-outcome choice of a winner.
- Each paired 95% CI is a 10,000-repeat bootstrap over 52 held-out partner-context identities, *exploratory and unadjusted for six comparisons*. Original reserved holdout is sealed.

## Actual numeric result (macro Spearman, 52 partner contexts)

| Method | Spearman | Delta vs unchanged V49 | 95% paired context-bootstrap interval |
|---|---:|---:|---|
| V49 standalone | **0.630900308** | — | — |
| V49 + ESM-2 8M, lambda=10 | 0.626193083 | -0.004707225 | [-0.008404573, -0.001850833] |
| V49 + ESM-2 8M, lambda=100 | 0.630839301 | -0.000061007 | [-0.000399402, +0.000269442] |
| V49 + ESM-2 8M, lambda=1000 | 0.630880535 | -0.000019773 | [-0.000092194, +0.000056729] |
| V49 + ESM-2 150M, lambda=10 | 0.625819626 | -0.005080682 | [-0.009707040, -0.001583261] |
| V49 + ESM-2 150M, lambda=100 | 0.630996200 | +0.000095892 | [-0.000498013, +0.000682502] |
| V49 + ESM-2 150M, lambda=1000 | 0.630933006 | +0.000032698 | [-0.000069034, +0.000139495] |

**Conclusion:** Stronger ESM-2 residual correction harms JUN performance; conservative corrections add effectively no measurable value. The 150M/lambda=100 result is numerically above V49 but its interval crosses zero and it is just one exploratory configuration among six. **No credible combined-model improvement was demonstrated**. Neither better structural fitness nor improved binder-design success has been measured.

## Why the original GATv2 + ESM-2 failed its own improvement gate

Original Gate C `results/diagnosis_stage_c_20260929_446644d3018d/decision.json` says: `No cross/both configuration met predeclared replicated validation criterion`. The frozen 292-train / 58-validation / 58-reserved example study ran 18 Stage C replications; each cross/both group retained a positive upper family-bootstrap interval, and the final test was not opened.

The companion `docs/POST_GATE_C_NOVELTY_AND_REDESIGN.md` identifies **unreliable independent target-interface geometry utility** as the central issue, with potential confounds due to target sequence/binder fold, graph connectivity and weak pose control. It **does not prove the unique causal failure reason**. The remedy must distinguish pose information from sequence/structure shortcuts, avoid recycling the frozen final holdout, and demand reproducible family-level gains.

## Implementation and reproducibility

`evaluate_v49_plus_esm2.py` is a standalone, source-only calibrated residual benchmark. It imports `src/v49_ra_sact_reference.py` and the existing `benchmarks/v49_external_plm_20261021/compare_v49_jun.py`, checks frozen public input hashes, replays the V49 decision policy, and verifies all 52 held-out V49 scores match their frozen predictions.

Run with a Python environment containing NumPy and the local public workbook:

```bash
python benchmarks/v49_esm2_integration_20261022/evaluate_v49_plus_esm2.py \
  --repo . \
  --workbook /path/to/public/jun_data3.xlsx \
  --out benchmarks/v49_esm2_integration_20261022/result.json
```

The script reuses 8M/150M predictions under `benchmarks/v49_external_plm_20261021` and never downloads weights or invokes GPU. Output is `result.json`. The evaluation is not an additional frozen V49 validation result; it is a post-hoc integration feasibility test.

## Necessary next gate for original de novo objective

To legitimately test **ESM-2 + GATv2 + V49**, source a new evaluation cohort with all three modalities on matched protein/partner/mutation IDs and a held-out endpoint. Test four arms: ESM-2; ESM-2 + GATv2; ESM-2 + V49; ESM-2 + GATv2 + V49, alongside source-only and structural baselines, with equal experimental label budgets and independent family-level test groups.

This is an input/protocol limitation, not a missing Python import. Do not fabricate missing structures, treat mutation-response Spearman as design success, or claim publication novelty. This branch does not alter the frozen V49 method, legacy PR #5/#6 or the protected original holdout.
