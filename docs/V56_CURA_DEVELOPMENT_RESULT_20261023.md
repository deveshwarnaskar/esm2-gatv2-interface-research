# V56 CURA-IF: trained development experiment and decision

Date: 2026-10-23. Branch: research/v56-cura-counterfactual-utility-20261023.
Predecessor: V54 commit 983c6ff. Original final holdout and PINDER test untouched.

## Architecture actually implemented

A trained post-logit CURA-IF development prototype with:
- Official frozen ESM-2 t6 8M (checkpoint SHA256 46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928) producing masked-binder layer-3 states, target layer-3 states, and final sequence logits.
- Trainable single-head GATv2 with 31-dimensional oriented N/CA/C interface features and a projected amino-acid logit residual.
- A shifted target-registration counterfactual with fixed edge features, edge count and binder degree. This is NOT a physically recomputed pose.
- A trainable utility router using ESM uncertainty, native-vs-counterfactual residual separation, residual magnitude, and contact degree.
- Masked binder sequence NLL + 0.25 counterfactual margin + 0.25 utility supervision + 0.1 do-no-harm penalty.

Formula: fused logits = ESM-2 logits + sigmoid(router) * projected GATv2 residual.

This is a fast post-logit prototype, NOT the V52 inside-transformer intervention. Both ESM-2 and GATv2 actually execute; GATv2, router and projection are trained. 96,738 trainable parameters. No V49 experimental response panels or target-specific measurements used.

## Fixed protocol

- Historical PINDER pilot: 6 train, 5 validation. Manifest payload SHA256 b7c51ff7c09b3deeaeb53ebc1f7307ca0574216b0701a7c39b3379304d6e13d4.
- Historical PINDER qualified source-derived development: 222 train, 62 development, all from previous TRAIN source; 47 family labels here, not equivalent to the earlier audit's 38 connected components. Manifest payload SHA256 59eed864168e2c571f23dc5311ee1e79b2e6d6b208b489406b328f03600e3272. Manifest in prior branch research/oriented-gatv2-trained-audit-20261022.
- Same deterministic 15% interface mask for all arms and all epochs; differs from prior V54 epoch-varying training masks.
- Seeds 7, 11, 23; three epochs; AdamW LR 0.001; fixed final epoch; no best-seed or best-epoch selection.
- Controls: ESM-2 only, routed GATv2, same GATv2 always-on, routed mean aggregation, shifted target-registration counterfactual.
- Three deterministic unit tests passed: counterfactual edge/degree preservation, deterministic registration shift, nonzero finite GATv2/router/projection gradients.
- Derived ESM cache and binary checkpoints kept locally; per-complex result JSON committed.

## Results: arithmetic mean across three seeds, complex-macro NLL (lower better)

| Dataset | Frozen ESM-2 | Routed GATv2 | Always-on GATv2 | Routed mean |
| --- | ---: | ---: | ---: | ---: |
| Pilot 5 validation | 2.514900 | 2.511138 | 2.488477 | 2.511022 |
| Larger 62 development | 2.686669 | 2.845734 | 3.028670 | 2.833980 |

Pilot: routed GATv2 improves only 0.003762 NLL (0.15%) vs ESM-2, below the suggested 1% gate; always-on GATv2 and mean aggregation do better. Top-1 recovery stays 0.106667. Native graph beats the counterfactual in 40% of seed-complex cases. Descriptive family-bootstrap 95% CI for routed GATv2 minus ESM-2 is [-0.00824,+0.00072], includes zero.

Larger development: routed GATv2 is WORSE than ESM-2 by +0.159064 NLL (5.9% relative), with top-1 recovery dropping from 0.176882 to 0.148528. Routed mean is also worse by +0.147311. Native graph beats the counterfactual in 48.4% of cases. Descriptive family-bootstrap 95% CI for routed GATv2 minus ESM-2 is [+0.0614,+0.3177]. Always-on GATv2 is worse still, so routing limits damage but does not restore accuracy.

## Decision: NO-GO for a positive publication claim on this formulation

The small-pilot signal does not transfer to the larger historical development split. Geometry-causality, GATv2-over-mean, and reliable improvement gates fail. This is a negative result for this specific implementation, not a proof that all counterfactual structural routing is impossible. The data are source-derived development, NOT independent confirmation or evidence of actual binder affinity/de novo success.

## Next scientifically justified changes, retaining BOTH ESM-2 and GATv2

1. Replace in-sample utility labels with cross-fitted source-family-heldout utility supervision to address source overfitting; test a constrained residual and abstention gate.
2. Replace the simple shifted-registration negative with geometry-consistent perturbed poses and degree/distance-matched alternatives; validate counterfactual difficulty and lack of shortcuts.
3. Predeclare source-family split and evaluate ESM-2, always-on GATv2, oriented mean, entropy-only gate, and full routing with paired family-level uncertainty. If mean matches GATv2, do not claim attention-specific gain.
4. Only after development passes, freeze architecture and run truly independent family-disjoint structural evaluation. Later use publication-disjoint SKEMPI or binding DMS to test interaction consequences.
5. RFdiffusion/ProteinMPNN integration is downstream and cannot substitute for proving the ESM-2+GATv2 mechanism.

## Reproducibility

Run with the existing WSL fair-ESM/Torch Python:
 /mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/bin/python

Set PYTHONPATH=src.
- python scripts/v56_train_cura.py --cache-only
- python scripts/v56_train_cura.py --seed 7 --epochs 3 --out results/v56_gatv2_seed7.json
- Repeat seeds 11,23 and --attention mean.
- For large source split, pass --manifest PATH_TO_QUALIFIED_SOURCE_MANIFEST --expected-train 222 --expected-val 62 --cache results/v56_large_esm_cache.pt to both cache and training.
- python scripts/v56_summarize_cura.py
- python -m unittest tests.test_v56_cura -v

All results and caveats remain visible in results/v56_summary.json and per-seed JSON. The original holdout was not opened or scored.
