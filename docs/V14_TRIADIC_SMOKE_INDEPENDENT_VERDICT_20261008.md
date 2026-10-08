# Triadic V14 smoke: independent negative verdict — 2026-10-08

**Verified decision: DO_NOT_ESCALATE_UNDER_FROZEN_RULE. The triadic V14 route failed its saved engineering advancement screen. This does not decide historical originality or establish a physical endpoint result.**

The concurrent triadic branch published its result at `2c5711d8218efa6dc465d75e5ed3e4cd6f7d4de2`. The exact saved result is `results/v14_nested_smoke_20261008_cd6a83b1/result.json`, Git blob `ef1e1af7c657a6dc105c6693154eab598d4cca7c`, SHA-256 `82b2635bc8ad91926b9dcc5389b6f33bdcd86fd287f914ab8c8dc1f53a758e9c`.

The protocol was frozen at `b3b70e3384771b7c2010067609876f5b029c6c4b`; protocol blob `b112e4ba6166f47f9888278a16121c29197f5a69`. This is a different train-derived split from the earlier V12 screen: 234 training and 58 development records, with manifest `cd6a83b1d2fedac1aedc71efd97e1f938690e2f6528373ed94916b079d39cc13`. Do not compare raw V12/V14 losses as if they used identical data. The saved evaluation contains 49 family aggregates and 153 masked positions.

## Independent arithmetic

| Family-macro NLL | Saved value |
|---|---:|
| Frozen base | 2.8895528794956857 |
| Standard adapter, actual registration | 2.8887078648521785 |
| Triadic V14, actual registration | 2.889552884361371 |

V14 minus base NLL is approximately **+4.86568519e-9**. Saved top-1 and top-5 accuracy are exactly unchanged versus base at saved precision. The reported family-bootstrap interval for the base NLL difference, `[-1.60567614497e-7, +1.65433299785e-7]`, includes zero. This audit reads that interval; it does not reproduce the bootstrap or estimate seed variation.

Define registration utility as rolled-registration NLL minus actual-registration NLL:

| Registration utility | Recomputed value |
|---|---:|
| Standard adapter | +2.58497640404e-5 |
| Triadic V14 | +2.02736885013e-8 |
| V14 minus standard | **-2.58294903510e-5** |

The predeclared rule requires both:
1. V14 minus standard actual NLL no greater than +0.02.
2. V14 minus standard registration utility at least +0.005.

The first condition passes: actual NLL difference is +0.0008450195091924684. The second fails, with a negative point estimate rather than the required positive gain. Both are required, so advancement is false.

The final V14 gate moved to approximately 0.00690853. This does not establish useful learned registration behavior. A nonzero gate and software tests do not substitute for a passed empirical rule.

## Scope and architecture decision

This is one seed, one epoch on historical training-derived development material, not independent confirmation. The saved source reports that original validation/final holdout was not scored; this independent audit verifies the saved flag but does not certify split membership. No source sequences, structures or holdout records were acquired here.

The triadic route now has production code but is rejected for immediate escalation under its frozen recipe. Preserve the result and do not silently amend its numerical rule. The separate local-swap V14 branch remains distinct, with its own implementation and protocol; this result does not reject or validate that route.

The preceding [category-centering equivalence verdict](V14_TRIADIC_EQUIVALENCE_VERDICT_20261008.md) remains a separate finding: the extra category-axis centering alone is redundant for relative-category probabilities under its stated contract. That mathematical argument is not a causal explanation of this negative smoke. Full-vocabulary training remains a qualification, and no causal failure attribution has been established.

Historical novelty of the complete composition remains unproved. Protein generation, docking and physical performance have not been validated by this reconstruction screen.

## Reproduction

```bash
python scripts/research_audit/verify_triadic_smoke_arithmetic.py \
  --input /path/to/published/pinned/result.json \
  --output /tmp/triadic_smoke_verification.json
```

The verifier checks the Git blob and SHA-256, reconstructs all five saved NLL/top-1/top-5 family macros, verifies the saved perplexity convention and recomputes utilities and the frozen gate. Altered source bytes are rejected. It performs no fitting, new model predictions or bootstrap rerun. Its committed output is `results/evidence_identifiability_audit_20261008/triadic_smoke_verification.json`.
