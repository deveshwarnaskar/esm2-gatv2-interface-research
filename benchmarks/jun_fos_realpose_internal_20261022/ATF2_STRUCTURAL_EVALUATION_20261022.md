# Third real-structure context: ATF2–JUN (22 October 2026)

**Completed with preexisting fixed experimental settings; no new tuning on target outcomes.**

- Source deposited experimental X-ray structure **PDB 1T2K** (<https://www.rcsb.org/structure/1T2K>), model 0. Chain D corresponds to ATF2 partner; chain C corresponds to JUN binder. This is a structural template, not the full exact experimental assay construct.
- The verified structural alignment covers all **29** assayed mutant positions, with 58 resolved Cα residues in both aligned chains. The assay construct has Cys at relative residue 20, whereas this deposited structure uses Ser there in both aligned chains. There are **36** cross-interface Cα contacts at 8 Å, involving 15 mutated JUN positions. No missing coordinates were imputed.
- Experimental response endpoint: JUN mutant interaction response in ATF2 context from the public 2024 bZIP panel. Frozen original V49, pretrained ESM-2 8M, original target-interface GATv2 weights, the same 12 V49 source-selected ATF2 anchor measurements, and **282 withheld** mutation responses. Three seeds 7/17/27, 15 adaptation steps, LR .015 as fixed before this ATF2 run.
- Original sealed final holdout not accessed; PDB coordinates sourced from RCSB (not generated); no de novo binder model evaluation.

| Model | Spearman (higher) | MAE (lower) | Top 10 precision |
|---|---:|---:|---:|
| V49 alone | 0.721744 | 0.322709 | 0.10 |
| Pretrained ESM-2 native unmasked logit margin | 0.539942 | incomparable raw score units | 0.00 |
| V49 + simple ridge calibration using ESM-2 and 12 anchors | **0.722964** | **0.130154** | 0.10 |
| Fully internally conditioned V49 → 3D GATv2 → ESM-2 (seed 7) | 0.721744 | 0.135250 | 0.10 |
| Same internal model (seed 17) | 0.721757 | 0.135254 | 0.10 |
| Same internal model (seed 27) | 0.721757 | 0.135239 | 0.10 |

**Ablation:** Zeroing internal V49 contributions changed final numerical response estimates by around 10⁻⁹ to 10⁻⁸, and shuffling the matched contact-edge geometric feature registration changed nothing to the reported numerical precision. Therefore the internally connected pathways were effectively silent in this third test.

This is the third distinct partner setting (FOS, JUN homodimer, ATF2) with an experimentally solved geometric template. **The original structural-conditioning problem remains unresolved.** The data show the implemented system executes but provides no credible new mutation-ranking improvement. More matched structure/response training contexts and a different, properly supervised geometric objective are required before de novo design gains could even be tested.

Full machine-readable outcomes and gates: `jun_atf2_internal_all3_ablation.json`. Alignment script: `audit_atf2_complex.py`. Reproduce:

```bash
PYTHONPATH=src:. python benchmarks/jun_fos_realpose_internal_20261022/evaluate_matched_fos_internal.py \
 --repo . --pdb benchmarks/jun_fos_realpose_internal_20261022/1t2k.pdb \
 --target ATF2 --chain-target D --chain-binder C \
 --workbook /path/to/jun_data3.xlsx \
 --out benchmarks/jun_fos_realpose_internal_20261022/jun_atf2_internal_all3_ablation.json \
 --seeds 7 17 27 --steps 15
```
