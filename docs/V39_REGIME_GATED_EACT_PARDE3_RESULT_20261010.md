# V39 Regime-Gated ESM-2 Calibrated Transfer (RG-EACT) — ParE3/ParD3 result — 2026-10-10

**FINAL STATUS: `V39_RG_EACT_PARDE3_STRICT_UPGRADE_FAIL`. Novelty claim: NONE. Protected original project final holdout remained SEALED.**

## Frozen question

V36 showed a strict sequence-anchored gain on the homologous JUN/bZIP network, whereas V37 and V38 showed that raw sequence distance and ESM-2 full-partner embeddings did not significantly improve the strong experimental-only transfer baseline on SH3. V39 prospectively tested whether a **training-only regime gate** could decide when an ESM-2 context prior is trustworthy on the independent ParE3/ParD3 context geometry.

The protocol, mapping, gate, thresholds, candidate grid, calibration budget, evaluation geometry, and promotion criteria were frozen before any V39 outer score at commit `ddbe5fcf1dd5ee4998942a038903d9c6f30d7466`.

## Frozen data/access

- Ding et al., Nature Ecology & Evolution 2022.
- Public source repository `ddingding/coevolution_mechanism`, pinned commit `4a03f7a105a2606e812dd8a4fa88272519ddab86`.
- 36 ParD3 single-mutant background contexts.
- 1,931 shared canonical ParE3 substitutions over 102 toxin positions.
- Per outer context: exactly 19 held-out-background calibration substitutions and 1,912 disjoint evaluation substitutions.
- Frozen ParD3 WT sequence / initiator-Met numbering map validated for all 36 background labels.
- Frozen ESM-2 8M checkpoint SHA-256 `46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928`, final layer 6, 320-dimensional mean-pooled normalized context embeddings.

## Primary result

| Arm | Macro Spearman | Centered RMSE | Top-50 overlap |
|---|---:|---:|---:|
| **RG-EACT** | **0.432863** | **0.321123** | **0.152778** |
| **Exact V29 ACST** | **0.432863** | **0.321123** | **0.152778** |
| Zero-target consensus | 0.404470 | 0.508783 | 0.086667 |

`RG-EACT - ACST` macro Spearman = **0.000000**.

20,000 paired held-out-background bootstrap, seed `20261010`:

- RG-EACT: mean `0.432863`, 95% CI `[0.332077, 0.539294]`.
- exact ACST: mean `0.432863`, 95% CI `[0.331686, 0.538954]`.
- consensus: mean `0.404470`, 95% CI `[0.300518, 0.515484]`.
- RG-EACT minus ACST: mean `0.000000`, 95% CI **`[0.000000, 0.000000]`**.

RG-EACT beat ACST on **0/36** contexts because the two predictors were exactly identical in every context.

## Regime-gate behavior

The ESM-2 prior was declared eligible in **0/36** outer contexts. Consequently an EACT expert was selected in **0/36** contexts.

This is not a runtime or integrity failure. It is the intended behavior of the frozen training-only safeguard: among the 35 source ParD3 backgrounds in each outer fold, ESM-2 sequence-space distance did not show the preregistered positive, one-sided Mantel-significant correspondence with complete mutation-landscape dissimilarity. The gate therefore fell back to exact experimental-only V29 ACST everywhere.

Example frozen training-side gate values are negative and non-significant (for example W41L: `rho=-0.0750`, one-sided `p=0.7894`), illustrating why the PLM prior was rejected without looking at the held-out evaluation outcomes.

## Frozen gate decision

- RG-EACT positive lower CI > 0: **PASS**.
- RG-EACT minus exact ACST lower CI > 0: **FAIL**.
- RG-EACT beats ACST on >=22/36 contexts: **FAIL (0/36)**.
- regime gate eligible in >=12/36 contexts: **FAIL (0/36)**.
- EACT selected in >=12/36 contexts: **FAIL (0/36)**.
- exact V29 ACST reproduction: **PASS**.
- exact V29 consensus reproduction: **PASS**.
- exact 19 calibration / 1,912 evaluation / zero overlap: **PASS**.
- all 36 background sequence mappings: **PASS**.
- source commit and ESM-2 checkpoint/embedding integrity: **PASS**.
- protected original final holdout sealed: **PASS**.

Therefore V39 is a formal strict-upgrade **FAIL**. Do not retune the ESM representation, Mantel test, threshold, permutation count, expert grid, probe rule, or promotion criteria on this checkpoint.

## Interpretation

V39 narrows the architecture claim substantially and usefully:

1. **Experimental low-shot calibrated sibling/context transfer remains the robust core mechanism.** It reproduces the independently positive V29 ParE3/ParD3 result unchanged.
2. **A generic full-protein PLM context prior is not universally informative.** On ParE3/ParD3, even the training contexts provide no reliable evidence that ESM-2 distance tracks mutation-landscape geometry.
3. **V36 remains a real homologous-bZIP-specific result, not a universal sequence-prior architecture.** V37/V38/V39 collectively argue that sequence anchoring must be treated as family/regime specific.
4. The regime gate itself behaved safely: when the PLM prior was unsupported, it degraded to exact ACST rather than hurting the outer prediction.

The strongest current general method is therefore **low-shot calibrated transfer of sibling/context mutation landscapes**, with optional auxiliary priors only when independently justified by training-side evidence. This result does not create an operator-level mathematical novelty claim; collaborative filtering, ridge/stacking, PLM embeddings, source weighting, and statistical gating are established ideas.

Raw result: `results/v39_regime_gated_eact_pard3_20261010/result.json`.
