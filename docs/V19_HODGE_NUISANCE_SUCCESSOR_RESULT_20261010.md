# V19 integrable-state + Hodge-nuisance successor — result — 2026-10-10

**Status: `V19_HODGE_NUISANCE_SUCCESSOR_FAIL`. Novelty claim: NONE. V8 confirmation and original validation/final holdout remain SEALED.**

The successor was frozen before fitting to test one failure-motivated hypothesis: whether an explicitly Hodge-orthogonal mutation-edge nuisance could absorb non-integrable measurement effects and thereby let the normalized V19 state potential retain more target-specific capability.

The exact frozen 4,717 complete bZIP54 mutation panels, 54-target panel, six held-out-bait folds, ESM2 representation, seed, optimizer and 8-epoch schedule were reused. This is iterative development evidence, not independent confirmation.

## Results

| Arm/component | Bait-macro target-profile Spearman | Centered profile RMSE | Top-1 |
|---|---:|---:|---:|
| A target-independent | 0.000000 | 0.801408 | 0.015339 |
| B scalar transition scorer | **0.203911** | 0.803860 | 0.022465 |
| C accepted V19 state-only | 0.182162 | 0.800671 | **0.024285** |
| H generative state component | 0.180368 | **0.794128** | 0.019916 |
| H total state+nuisance measurement model | 0.178994 | 0.795700 | 0.017853 |

Paired bait bootstrap for `H_state - A`: mean `+0.180368`, 95% CI `[+0.138481,+0.223776]`.

`H_state - B`: mean `-0.023543`, 95% CI `[-0.046409,+0.001829]`.

`H_state - C`: mean `-0.001794`, 95% CI `[-0.020441,+0.017227]`.

H-state beat A on **97.06%** of held-out baits. The learned nuisance bases respected the frozen Hodge constraint to numerical precision: maximum absolute post-projection row-sum/divergence `1.42e-7`.

## Frozen checks

- H-state beats A by >=0.05 and bootstrap lower >0: **PASS**.
- H-state within 0.02 of B: **FAIL** (`B-H = 0.023543`).
- H-state exceeds accepted C (`0.182162`): **FAIL** (`H = 0.180368`).
- H-total centered RMSE no worse than accepted B (`0.803860`): **PASS** (`0.795700`).
- H-state beats A in >=70% baits: **PASS** (97.06%).

Formal decision: **FAIL**. Do not retune nuisance rank, widths, loss weights or thresholds on this endpoint.

## Mechanistic conclusion

The nuisance channel improved quantitative centered RMSE but did **not** transfer that gain into the generative state potential. Therefore simply adding a separate non-integrable error sink is not the missing V19 mechanism.

The stronger next hypothesis is narrower: the integrable generator should be obtained as the **Hodge gradient projection of an expressive pairwise transition field itself**, rather than learned as a separate restricted state network. This would allow the same pairwise-capable model class that approaches scalar B to learn the full mutation field, while only its mathematically integrable gradient component is permitted to define the normalized 20-AA sequence distribution. That is a distinct architecture and requires its own prior-art/freeze before any fit.

Raw result: `results/v19_hodge_nuisance_successor_20261010/result.json`.
