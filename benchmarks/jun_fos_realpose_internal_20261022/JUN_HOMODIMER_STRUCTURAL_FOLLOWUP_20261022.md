# Second real-geometry partner: JUN–JUN homodimer (2026-10-22)

## Outcome-blind qualification

PDB **1JUN** (<https://www.rcsb.org/structure/1JUN>) is an experimental c-Jun homodimer NMR ensemble (seven conformers). We used conformer/model 0, chains A (partner) and B (binder). Its deposited 44-residue chains overlap the 62-amino-acid JUN constructs from the public 2024 assay. Strict local sequence mapping supplies **36 aligned Cα positions on each chain**, with **zero sequence mismatches among those aligned positions** and coverage of **all 29 distinct assayed mutant positions**. The 8 Å Cα contact graph has **35 edges**, touching **15** of the assayed positions. This is real experimental geometry for a shorter structural construct, not an independently determined structure of the full 2024 assay construct.

The same code, hyperparameters (15 steps, learning rate 0.015), random initialization seeds (7, 17, 27), frozen 8M ESM-2 checkpoint, legacy GATv2 weights, and source-only V49 six-fold protocol from the FOS experiment were used without tuning after inspecting the FOS outcomes.

The JUN assay condition is one of 52 experimentally measured partners, and **282 mutation responses remained withheld** while the internal gate/head learned from **12 visible calibration mutations**.

## Held-out results in the JUN partner context

| Prediction arm | Spearman ↑ | Top-5 precision ↑ | Top-10 precision ↑ | MAE ↓ |
|---|---:|---:|---:|---:|
| Frozen V49 alone | **0.963512** | **0.60** | **0.70** | 0.478137 |
| ESM-2 known-reference native logit margin (unscaled) | 0.805947 | 0.40 | 0.30 | 5.118500 (incompatible units) |
| V49 + source-calibrated 12-label ESM-2 ridge | 0.961262 | **0.60** | 0.50 | 0.226256 |
| V49 conditioned *inside* GATv2 and ESM-2, seed 7 | 0.955020 | **0.60** | 0.50 | **0.206534** |
| Same model, seed 17 | 0.955020 | **0.60** | 0.50 | **0.206527** |
| Same model, seed 27 | 0.955142 | **0.60** | 0.50 | 0.206647 |

Numerical response MAE is reduced by scalar calibration and training, but **mutation ranking is degraded relative to frozen V49**. Moreover, ablation shows that the internally conditioned architecture does NOT cause most of the numerical MAE difference:

| Seed | Mean absolute score change after removing V49 internal conditioning | Mean absolute change after matched graph edge-feature permutation |
|---|---:|---:|
| 7 | 0.00001365 | 0.00000136 |
| 17 | 0.00003652 | 0.00000138 |
| 27 | 0.00004113 | 0.00000135 |

Thus the apparent numerical improvement primarily comes from the simple supervised response head fitted to the 12 target calibration labels, not learned physical interface utility. A regression baseline trained identically would be needed before claiming the internal neural network offers any value.

## Comparison with FOS heterodimer

| Partner | Structure | Frozen V49 rank Spearman | Internal model, seed 7 | Original 3D geometry evidence |
|---|---|---:|---:|---|
| FOS | 1FOS, X-ray heterodimer; C20→S mismatch in each chain vs assay | **0.955806** | 0.944275 | 48 CA graph edges, 17 mutated contact sites |
| JUN | 1JUN, NMR homodimer; 36 exact aligned residues each chain | **0.963512** | 0.955020 | 35 CA graph edges, 15 mutated contact sites |

Both tests are **retrospective within the SAME JUN reference family** (not independent cross-family replication), with different interaction partners and independently solved structural templates. The training procedure was tiny-scale, and V49 was extremely strong in both partner contexts.

**Decision:** Do not promote this internal architecture based on these results. It runs and accepts real experimental structures, but the new internal conditioning gates are effectively silent. The correct path toward the original architecture goal requires matched, diverse partner geometries and response-labeled training across substantially more contexts, a genuinely structure-dependent objective, and separate partner/family testing. Do not keep adapting parameters to these revealed evaluation outcomes.

## Reproduction and provenance

Run from repository root with cached official ESM-2 8M, PyTorch, NumPy, Biopython and the unchanged public source `jun_data3.xlsx`:

```bash
export PYTHONPATH=src:.
python benchmarks/jun_fos_realpose_internal_20261022/audit_jun_homodimer.py
python benchmarks/jun_fos_realpose_internal_20261022/evaluate_matched_fos_internal.py \
  --repo . --pdb benchmarks/jun_fos_realpose_internal_20261022/1jun.pdb \
  --target JUN --chain-target A --chain-binder B \
  --workbook /path/to/jun_data3.xlsx \
  --out benchmarks/jun_fos_realpose_internal_20261022/jun_jun_internal_all3_ablation.json \
  --seeds 7 17 27 --steps 15
```

Source: PDB **1JUN**, RCSB PDB; 1996 NMR c-Jun homodimer structure, <https://doi.org/10.2210/pdb1JUN/pdb>. Mutational experiment: `The genetic architecture of protein interaction affinity and specificity`, 2024 <https://doi.org/10.1038/s41467-024-53195-4>.

Full per-arm scores, input hashes, alignment record, geometry metadata, and each fit's gates are in `jun_jun_internal_all3_ablation.json`. Original PR #5/#6 and the reserved final holdout are untouched.
