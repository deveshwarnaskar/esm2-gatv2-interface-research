# V57 — completed constrained ESM-2 + GATv2 development model

Date: 2026-10-23. Isolated branch: `research/v57-constrained-esm2-gatv2-20261023`. Parent: V56 `ba911d3`. Original PINDER test and protected final holdout remain sealed.

## What is implemented and trained

- **Sequence pathway:** official **frozen ESM-2 t6 8M** (`esm2_t6_8M_UR50D`). Its layer-3 binder/target representations and final masked-binder logits are computed by actual ESM-2 forwards, not substituted with learned or synthetic embeddings.
- **Structural pathway:** trainable single-head, bipartite **GATv2** on contact-specific 31-dimensional oriented N/CA/C edges with target sequence features; binder receives messages from target. One matched trainable **mean aggregation** implementation is an ablation.
- **Reliability pathway:** confidence router using ESM entropy, maximum sequence confidence, binder contact degree, and structural message magnitude. Trained jointly with graph and output projection.
- **Exact fallback/trust:** fused logits = frozen ESM logits + `0.15*tanh(router*projected_graph_delta/0.15)`. Every logit is capped at an absolute 0.15 correction; empty-contact graphs preserve ESM logits *exactly*. The cap is an engineering safety constraint, not an empirically validated trust calibration.
- Loss: masked-residue NLL + 0.5 * KL(frozen ESM distribution || fused distribution) + 0.1 * squared excess NLL harm. The unobserved target binder experimental responses are **not** used.
- Training: historical PINDER original TRAIN-derived **222 train / 62 development**, **47 recorded development family labels**, same cache and fixed 15% deterministic interface masks as V56, AdamW LR=0.001, **2 fixed epochs**, seeds 7/11/23. Two aggregation arms, six actual fitted models, 6 checkpoint files. No validation-selected best seed/epoch.
- Frozen embedding cache, `results/v56_large_esm_cache.pt`, is derived from the real ESM checkpoint by V56's `scripts/v56_train_cura.py --cache-only`; its 103 MB bytes are kept locally and not committed. The V57 runner checks 222/62 examples. Manifest SHA is recorded in outputs.
- The V57 head is a **post-logit** structural correction. It is not the earlier V52 inside-transformer interface adapter. Do not conflate the two.

## Matched development results

All are **macro per-complex** metrics averaged over the same 62 dev examples and three seeds.

| Model | Masked-residue NLL ↓ | Top-1 recovery ↑ |
|---|---:|---:|
| Frozen official ESM-2 | **2.686669** | **0.176882** |
| GATv2 bounded correction | **2.684723** | **0.172446** |
| Mean bounded correction | **2.687413** | **0.167070** |

GATv2 minus ESM NLL = **-0.001947** (0.072% relative improvement). Descriptive family-cluster 95% bootstrap interval **[-0.01131,+0.00917]**, crosses zero. GATv2 minus matched mean NLL = **-0.002691**, interval **[-0.00724,+0.00206]**, crosses zero. GATv2 top-1 minus ESM = **-0.004435** (worse), interval **[-0.03316,+0.01518]**. Shuffling target sequence representations (same geometry, not a real wrong pose) degrades NLL by only ~0.00688 vs original GATv2, with CI crossing zero.

Per-seed GATv2 NLL: 2.680915 / 2.683073 / 2.690180. Mean NLL: 2.679198 / 2.692289 / 2.690752.

**Decision: development NO-GO for claiming improvement**. Required gates—at least 1% NLL gain, statistically differentiated attention-vs-mean, and no top-1 loss—all failed. This fixes the uncontrolled large regression of V56, but does not establish learned interface advantage, physical pose causality, de novo design improvement, or binder affinity. The family bootstrap is descriptive and not independent validation.

## Reproduce on Windows PC with WSL

Worktree: `D:\V57_ESM2_GATv2_Constrained_20261023`.
Fair ESM Python: `/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python`. Use `PYTHONPATH=/mnt/d/V57_ESM2_GATv2_Constrained_20261023/src`.

```bash
cd /mnt/d/V57_ESM2_GATv2_Constrained_20261023
export PYTHONPATH="$PWD/src"
PY=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python
CACHE=/mnt/d/V56_CURA_Interface_20261023/results/v56_large_esm_cache.pt

$PY -m unittest discover -s tests -p test_v57_constrained.py -v
$PY scripts/v57_train_constrained.py --cache "$CACHE" --out results/v57_gatv2_seed7.json --attention gatv2 --seed 7 --epochs 2
# Repeat seeds 11,23 and with --attention mean --out results/v57_mean_seedXX.json
$PY scripts/v57_summarize_constrained.py --results results --out results/v57_summary.json
```

## Run true ESM-2 + graph inference on a resolved target/binder record

```bash
$PY scripts/v57_score_complex.py \
  --manifest results/pilot_manifest.json \
  --example-id '2fyu__E1_P13272--2fyu__G2_P13271' \
  --checkpoint results/v57_gatv2_seed7.pt \
  --max-positions 5 \
  --out results/v57_end_to_end_smoke.json
```

This end-to-end smoke test **passed** on one historical *train* complex: official ESM-2 forward + oriented graph + saved trained GATv2 weights + five masked-residue predictions. It does not establish mutation or binding effects. `--position` accepts a 1-based binder residue index within the 8 Å interface. Inference requires an aligned target/binder structure manifest and N/CA/C positions. It does not yet accept arbitrary RFdiffusion outputs without preprocessing.

## Artifacts and safeguards

- `src/interface_esm/v57_constrained.py`: trained structural head.
- `scripts/v57_train_constrained.py`: executable source-only trainer, saved binary model.
- `scripts/v57_summarize_constrained.py`: paired 3-seed/2-arm comparison + deterministic family-cluster bootstrap.
- `scripts/v57_score_complex.py`: official frozen ESM-2 end-to-end structure inference.
- `tests/test_v57_constrained.py`: 3 deterministic tests of bounded correction, actual gradients and empty-interface fallback.
- `results/v57_*.json`: six complete fit/evaluation records, overall comparison and one real-complex smoke test.
- `results/v57_*.pt`: six **trained head** checkpoints (these do not redistribute the frozen ESM-2 pretrained checkpoint, which comes from the external ESM dependency).

Preserve V49/V52–V56 and their negative audits, original PR #5/#6, and original sealed holdout. The next decision should depend on a **true family-independent structure/assay benchmark**, not another modification scored repeatedly on this 62-complex development split.

