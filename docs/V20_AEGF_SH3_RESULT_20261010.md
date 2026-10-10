# V20 Adaptive Evidence-Gated Fusion — frozen SH3 result — 2026-10-10

**FINAL STATUS: PASS for the preregistered performance-first SH3 cross-partner adaptation gate.**

**Novelty claim: NONE. Protected original final holdout: SEALED. PR #5, PR #6, V8 confirmation, V19 negative confirmation, and all prior negative checkpoints remain preserved.**

## What was frozen before V20 outer scores were read

The preregistration is `docs/V20_AEGF_SH3_FREEZE_20261010.md` at commit `675f1aa6289020d41087f51c424715ad0da16c9c`.

V20 was allowed to overlap existing guidance/fine-tuning/empirical-Bayes ideas. The objective was performance, not exact novelty. The same complete-58 Myo3 SH3 cohort, same eight partners, same 19 non-WT candidate substitutions, and same four held-out-partner folds from the V19 confirmation were retained.

For each outer fold, the fixed expert family contained frozen ProteinMPNN `P0`, cross-partner mutation consensus, and ProteinMPNN/consensus blends with or without a variance reliability gate. Expert/beta selection was performed only by leave-one-training-partner-out inner validation among the six training partners.

## Result

| Arm | Macro panel Spearman | Top-1 | Top-3 |
|---|---:|---:|---:|
| **V20 AEGF** | **0.753717** | **0.461207** | **0.739224** |
| Cross-partner consensus | **0.753717** | **0.461207** | **0.739224** |
| Frozen ProteinMPNN P0 | 0.347837 | 0.254310 | 0.450431 |
| Historical failed V19 K | 0.322089 | — | — |

20,000-repeat frozen bootstrap:

- V20: mean `0.753717`, 95% CI `[0.738691, 0.768436]`.
- V20 - P0: mean `+0.405879`, 95% CI `[+0.381881, +0.430906]`.
- V20 - cross-partner consensus: exactly `0.0`, because the inner selector chose the consensus expert in every outer fold.

V20 beat P0 in per-target macro Spearman for **8/8** held-out partners.

Per-partner V20 Spearman:

| Partner | V20 | P0 |
|---|---:|---:|
| Aim21 | 0.824682 | 0.366394 |
| Arc18 | 0.830490 | 0.373654 |
| Bbc1 | 0.803509 | 0.303267 |
| Bzz1 | 0.563339 | 0.254446 |
| Lsb3 | 0.689262 | 0.366183 |
| Osh2 | 0.734332 | 0.368270 |
| Pan1 | 0.750363 | 0.349093 |
| Srv2 | 0.833757 | 0.401391 |

Focused tests before the scored run: **5 passed**.

Full repository tests after the scored run: **201 passed, 3 skipped**.

## What the result actually means

The gate passed very strongly, but the mechanistic interpretation is deliberately conservative.

The inner selector chose **`CONSENSUS` with beta 0 in all four outer folds**. Therefore the large gain is not evidence that the variance gate, ProteinMPNN fusion, or another newly learned component improved prediction. The decisive signal is a highly reproducible mutation effect shared across the other training partners.

This is scientifically useful: in this SH3 network, mutation measurements against several known partners provide an extremely strong prior for the mutation ranking of an unseen partner. That signal is substantially stronger than the frozen ProteinMPNN structural prior in this access regime.

However, it changes the scope of the claim. This is a **data-rich cross-partner adaptation architecture**, not a cold-start de-novo binder designer. For each held-out partner, the model is allowed to use the same binder mutation library measured against six different partners; it never uses measurements from the held-out partner itself.

## Decision

**Keep V20 as a strong positive architecture checkpoint for cross-partner experimental adaptation. Do not represent the 0.7537 result as proof that V20 is better than BA-DDG, StaB-ddG, ProteinGuide, USP-ddG, or other published methods, because those methods are evaluated on different tasks/datasets/splits.**

The next high-priority test is therefore not another SH3 retune. It is one of:

1. reproduce V20 on an independent multi-partner dense substitution family, or
2. port the strongest published baselines onto a common benchmark/access regime, or
3. build a cold-start structural/sequence successor that tries to recover part of the cross-partner consensus advantage without requiring mutation measurements from sibling partners.

The protected original final holdout remains sealed.

Raw machine-readable result: `results/v20_aegf_sh3_20261010/result.json`.
