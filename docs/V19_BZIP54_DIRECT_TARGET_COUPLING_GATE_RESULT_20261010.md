# V19 bZIP54 direct measured target-coupling gate — result — 2026-10-10

**Status: `V19_BZIP54_DIRECT_TARGET_COUPLING_GATE_FAIL` (borderline near-pass). Novelty claim: NONE. V8 confirmation and original project validation/final holdout remain SEALED.**

The corrected protocol was frozen before model fitting. It evaluates the target-dependent component of the normalized V19 design energy using within-mutation centered quantitative loss, because the fixed target-independent ProteinMPNN prior offset cancels across target rankings/softmax but not from raw uncentered MSE. Runtime-only PCA/cache/memory corrections were also frozen before the accepted fit and did not use assay outcomes for tuning.

## Cohort

Pinned GSE306110 Table S1 SHA256: `fc83694a9197a92f4335dce4819d866346d726dbffbc5cdf27693a26a44ac9c2`.

The frozen source QC produced **34,565** candidate single-AA mutation panels and **4,717** exact mutation identities with all **54** measured target contexts. Evaluation held out entire mutated bZIP baits in six predeclared folds; **34 baits** contributed to the final macro evaluation.

## Primary results

| Arm | Description | Bait-macro target-profile Spearman | Centered profile RMSE | Top-1 target accuracy |
|---|---|---:|---:|---:|
| A | target-independent normalized energy | 0.000000 | 0.801408 | 0.015339 |
| B | target-aware scalar mutation scorer | **0.203911** | 0.803860 | 0.022465 |
| C | **V19 coupled normalized 20-AA energy** | **0.182162** | **0.800671** | **0.024285** |
| D | V19 MSE-only ablation | 0.180021 | **0.795714** | 0.018795 |

Paired bait bootstrap differences in target-profile Spearman:

- `C - A = +0.182162`, 95% CI **[+0.138948, +0.226013]**.
- `C - B = -0.021749`, 95% CI **[-0.047782, +0.006152]**.
- `C - D = +0.002142`, 95% CI **[-0.015853, +0.021081]**.
- C beat A in **91.18%** of held-out baits.

## Frozen advancement checks

1. C beats A by at least +0.05 and C-A bootstrap lower bound > 0: **PASS**.
2. C is within 0.02 Spearman of scalar B: **FAIL**. B-C = **0.0217488434**, missing the frozen tolerance by only **0.0017488434**.
3. C beats MSE-only D in mean target-profile Spearman: **PASS**.
4. C beats A in at least 70% of held-out baits: **PASS**.

Therefore the prospectively frozen decision is **FAIL (4/5 checks passed)**. The 0.02 tolerance must not be widened post hoc.

## Interpretation

This is not a collapse of the V19 mechanism. The normalized generative energy clearly learned target-dependent information: its target-profile Spearman was +0.182 above the target-independent control with a bootstrap interval entirely above zero, and it beat the target-independent model for 91.18% of held-out baits.

The decisive miss is narrow: the generative state-energy model trailed the unconstrained scalar mutation scorer by 0.02175 Spearman, only 0.00175 beyond the frozen allowable gap. The paired C-B confidence interval crosses zero, so this experiment does not establish that C is reliably worse than B; nevertheless the preregistered tolerance makes the formal decision a fail.

Secondary metrics are consistent with a representational rather than gross capability failure. C had slightly lower centered-profile RMSE than B (`0.800671` vs `0.803860`) and slightly higher measured-top-target accuracy (`0.024285` vs `0.022465`). These are descriptive only and cannot override the primary frozen rule.

The most plausible architectural bottleneck is therefore the **integrability constraint** of the normalized 20-AA design energy: mutation effects are forced to be differences of per-amino-acid state energies, while scalar B can model an arbitrary `(WT, mutant, target)` transition. A scientifically justified successor should address this exact state-versus-transition expressivity gap without discarding the normalized V19 design distribution or retuning this same gate.

## Decision

Preserve this result as a borderline negative mechanism checkpoint. Do not open V8 confirmation or the original validation/final holdout. Do not relabel V19 as validated or novel. Before any successor fit, audit the exact prior art for a decomposition that separates a generative, integrable target-conditioned 20-AA state potential from non-integrable mutation-pair nuisance effects, with target-choice supervision tied only to the generative state potential.

Raw result: `results/v19_bzip54_direct_target_coupling_gate_20261010/result.json`.
