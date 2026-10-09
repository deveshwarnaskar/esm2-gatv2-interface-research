# JUN structural-context endpoint gate — result — 2026-10-09

**Status: `JUN_STRUCTURAL_CONTEXT_ENDPOINT_FAIL`. Novelty claim: NONE. No architecture was fit. Protected validation/final holdout and V8 confirmation remain SEALED.**

The prospective gate was frozen and pushed before scoring. An initial execution aborted without writing a result because some null permutations made a position's Spearman statistic undefined; the null-domain redraw rule was then documented, committed and pushed before the successful rerun. The observed cohort/statistic and all pass thresholds were unchanged.

## Source and structure QC

All five prospectively selected ModelArchive complexes passed the predeclared structure checks. Chain A exactly matched the same 62-aa JUN sequence and chain B exactly matched its pinned physical partner sequence in every model. Relative to the FOS-model JUN backbone, aligned JUN C-alpha RMSDs were `0.00–1.04 A`; minimum interchain heavy-atom distances were `2.56–2.63 A`; and each partner placed `18–20` JUN positions within the 8-A C-alpha support.

The source audit recovered `26,648` post-QC assay rows and `2,707` finite single-substitution partner-specific (`spe`) rows across the five selected partners. There were `31` JUN positions with any finite specificity measurement.

## Frozen primary result

Only `14` positions satisfied the complete statistical eligibility rule, below the predeclared minimum of `20`.

Among those 14 positions, the structural signal itself was positive and statistically strong:

- equal-position mean Spearman correlation between local structural-context distance and measured partner-specific mutation-profile distance: `+0.3073795995239757`;
- deterministic 20,000-position bootstrap 95% interval: `[+0.1404601891919071, +0.4730726853194357]`;
- deterministic 5,000-permutation one-sided p-value: `0.001799640071985603`.

The null implementation required `3,396` seeded within-position redraws across all 5,000 permutations because a subset of partner-label permutations produced constant structural distances on an incomplete measured-pair subset; this behavior was prospectively clarified before the successful rerun and is recorded in the machine-readable result.

## Decision

The gate required **all** four conditions, including at least 20 eligible positions. Therefore this is formally a **failed gate**, despite the positive effect size, positive bootstrap interval and low permutation p-value. Do not lower the 20-position threshold, loosen the >=15 shared-mutant requirement, alter the 8-A environment support, add targets after seeing this result, or call the same gate a pass.

The result is nevertheless important descriptive evidence: in this one bZIP family, the five source-deposited predicted partner environments track measured partner-specific amino-acid preference shifts in the expected direction. It is not sufficient under the frozen protocol to authorize architecture fitting, and the predicted-structure provenance further limits the claim.

Per the prospective stop rule, immediate JUN structure-conditioned architecture fitting is not authorized. The next project step should not be another post-hoc head or threshold on this same endpoint; it must either obtain genuinely independent evidence with adequate coverage or pivot the paper contribution toward the controlled benchmark/mechanistic findings already established.

Raw machine-readable result: `results/jun_structural_context_endpoint_20261009/result.json`.
