# KRAS structural endpoint signal gate — result — 2026-10-09

**Status: `KRAS_STRUCTURAL_ENDPOINT_SIGNAL_FAIL`. Novelty claim: NONE. No architecture was fit. Protected validation/final holdout and V8 confirmation remain SEALED.**

The prospective gate was frozen and pushed before this analysis. It used the five previously score-blind structure-passing KRAS partner contexts (RAF1, PIK3CG, RALGDS, DARPin K27, DARPin K55), the byte-pinned Weng et al. Table S4 DMS data, exact common canonical single-amino-acid substitutions, and the already-frozen fixed-backbone structure harmonization procedure.

## Frozen cohort recovered

- common canonical substitutions across all five assays: `2,374`;
- mapped KRAS positions carrying those substitutions: `156`;
- positions with at least one partner contact/non-contact switch: `18` (minimum gate was 10);
- exact assay-to-6VJJ alignment: `166` complete identity-matched positions, zero aligned identity mismatches and zero backbone-incomplete exclusions.

The previously frozen contact geometry reproduced plausible interface sizes: RAF1 `16`, PIK3CG `16`, RALGDS `17`, DARPin K27 `22`, DARPin K55 `22` mapped-contact positions.

## Primary result

The predeclared position-macro statistic was positive:

`mean[ |scaled mutation effect|_contact - |scaled mutation effect|_noncontact ] = +0.22795452552321738`.

The raw unscaled analogue was also positive (`+0.13037354715391097`). However, the prospective uncertainty criteria did not pass:

- deterministic 20,000-position bootstrap 95% interval: `[-0.034566788676621905, +0.5287192529684639]`;
- deterministic 5,000-permutation one-sided p-value: `0.05818836232753449`.

The gate required a bootstrap lower bound above zero **and** permutation `p < 0.05`. Both requirements failed. This is therefore a failed gate, not a positive result rescued because the point estimate or p-value looked encouraging.

## Decision

Do **not** fit a new structure-conditioned architecture on this KRAS endpoint under this frozen route. Do not change the contact cutoff, statistic, scaling, eligible-position rule, bootstrap, permutation scheme, or significance threshold after observing this result and call it the same experiment.

The result is still informative: the direction of effect is compatible with contact-localized partner specificity, but the current one-family KRAS structural endpoint does not provide sufficiently stable prospective evidence. The next architecture attempt requires a genuinely new evidence source/endpoint rather than another KRAS threshold or feature tweak.

Raw machine-readable result: `results/kras_structural_endpoint_signal_20261009/result.json`.
