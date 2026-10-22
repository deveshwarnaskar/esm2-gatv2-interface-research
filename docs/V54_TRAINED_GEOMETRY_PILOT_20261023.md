# V54 trained geometry pilot: measured results and publication gate

Date: 2026-10-23 (Asia/Kolkata)  
Branch: `research/v54-trained-v52-geometry-pilot-20261023`  
Status: **trained and evaluated, negative/near-null small pilot — not a publishable protein-design gain**

## What was actually trained

The official, pretrained **ESM-2 8M** was held frozen, and the interface-graph adapter was updated with AdamW on masked native-residue cross-entropy. The fixed historical PINDER pilot contains exactly **6 train and 5 validation complexes**. The six records marked `test` and the original separately sealed final holdout were not used. Training masks varied by epoch; validation masks were fixed. Validation determined the best epoch. The 3 independent seeds were 7, 11, and 23, each with three epochs and learning rate 0.001 on the CPU.

Two trained interface models were compared against the same frozen ESM-2 prediction:
- **V52-oriented with no response panel:** 31-dimensional C-alpha distance + oriented N/CA/C backbone geometry, injected into ESM-2's internal representations after transformer layer 3. Without a response panel, **this is its GATv2 geometry-only fallback**; no V49 conditioning occurs.
- **Matched ordinary GATv2 baseline:** 16-dimensional C-alpha distance-RBF contacts, also injected after layer 3; no mutation evidence.

The V52 adapter has **113,092 registered trainable parameters, of which 85,953 received gradients** on the last training step. The remaining **27,139 response-branch parameters received no gradients** (because there were no experimental-response inputs). The ordinary GATv2 adapter has **84,033 parameters, all participating**. Counts refer to this exact pilot architecture, not total frozen ESM-2 parameters.

## Results (validation macro loss; lower is better)

| Seed | Plain frozen ESM-2 | Trained V52 geometry | Trained CA-only GATv2 |
|---:|---:|---:|---:|
| 7 | 2.51490006 | 2.51493196 | 2.51489744 |
| 11 | 2.51490006 | 2.51499352 | 2.51492372 |
| 23 | 2.51490006 | 2.51491184 | 2.51495953 |
| **Mean** | **2.51490006** | **2.51494578** | **2.51492689** |

All six runs selected epoch 1 as best validation loss. Each run's geometry gate changed from its zero initialization, so adapter optimization did occur. The evidence-specific V52 gate stayed at zero, correctly reflecting the lack of response data.

**Conclusion:** Neither trained graph adapter produces a reproducible, meaningful improvement over ESM-2 alone in this pilot. Mean V52 change vs ESM-2 is **+0.00004571 NLL (worse)**. The CA-only graph baseline yields **+0.00002683** on average (also worse). The CA-only model beats ESM-2 in one seed by only 0.00000262, too small to interpret as meaningful. This is a tiny mechanism-development cohort, not independent design validation.

The earlier V53 60-position zero-gate check had **NLL 2.661236**, which used a **different masking protocol**. It must not be numerically compared to the V54 2.514900 baseline as an architecture effect.

## Why not train a purported "V49-embedded de novo model" here?

Actual frozen V49 RA-SACT computes calibrated mutation-response transfer from matched **measured reference landscapes**. The PINDER sequence-structure pilot has **no linked V49 response panel or independent mutation-response labels**. The historical JUN/other V49 assays and PINDER structure data are **not a validated joint sequence/target/geometry/endpoint cohort** (see `docs/V52_EVIDENCE_CONDITIONED_GEOMETRY_AUDIT_20261022.md` and prior `INTERNAL_V49_ESM2_GATV2_PROTOTYPE_20261022.md`). Mixing them without verified mappings would risk invalid biological labels and a false design claim. The V49 original algorithm remains frozen; the new response mechanism was NOT trained and is NOT validated.

For genuinely de novo proteins, the V49 reference-response input is absent. A separate no-measurement model would need independently measured families for training, strict homolog-separated evaluation and a well-defined target; simply filling response matrices with nearest-neighbor guesses is not supported.

## Novelty and publication check

Architecture-specific originality is **unverified**, and publication-quality gains are **not demonstrated**. Comparable prior art includes:
- SPURS, *Nature Communications* (2025): trained ProteinMPNN-to-ESM-2 internal adapters on large experimental stability datasets; https://www.nature.com/articles/s41467-025-67609-4
- LM-Design, ICML 2023: pretrained sequence PLM plus structure-conditioned adapters for design; https://proceedings.mlr.press/v202/zheng23a.html
- InstructPLM-mu, *Briefings in Bioinformatics* (published 2026-10-09): ESM-2 structural fine-tuning and fusion comparison; https://doi.org/10.1093/bib/bbag400
- SurfDesign, KDD 2026: structure/surface-conditioned protein representation for design; https://arxiv.org/abs/2606.07567

None is established as an identical implementation of V52, but generic ESM-2 + structural attention + response reliability is not enough to claim an unprecedented method.

## Decision and next research gate

**Do not promote V52/V54 as accurate or publishable protein design.** First secure a verified family-separated, *task-aligned* cohort combining sequence, target context, valid backbone geometry and real held-out mutation-response data. Train the response-conditioned branch only with permissible source-derived evidence, compare with a matched late-fusion V49 control and no-evidence structural model, and preregister the independent evaluation before unsealing any separate dataset. The original protected final holdout remains sealed.

### Reproduce

Run from this branch with the fair-esm + torch WSL environment already present on D:

```bash
cd /mnt/d/V54_Train_V52_Pilot_20261023
export PYTHONPATH=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/lib/python3.12/site-packages:src
P=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv/bin/python
for seed in 7 11 23; do
  "$P" scripts/v54_train_v52_geometry_pilot.py --repo . --out "results/v54_train_v52_geometry_seed${seed}.json" --arch v52_oriented --seed "$seed" --epochs 3
  "$P" scripts/v54_train_v52_geometry_pilot.py --repo . --out "results/v54_gatv2_ca_seed${seed}.json" --arch gatv2_ca_baseline --seed "$seed" --epochs 3
done
/usr/bin/python3 scripts/v54_aggregate_training.py --root . --out results/v54_matched_training_summary.json
```

### Committed artifacts

- Training executable: `scripts/v54_train_v52_geometry_pilot.py`
- Aggregation/integrity executable: `scripts/v54_aggregate_training.py`
- Six adapter-only .pt checkpoints and six JSON reports under `results/`
- Aggregate: `results/v54_matched_training_summary.json`

