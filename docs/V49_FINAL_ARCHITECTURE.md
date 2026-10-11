# V49 RA-SACT — final architecture specification

**Name:** Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)  
**Status:** frozen architecture; V49 R1 PASS; publication-candidate evidence package complete  
**Canonical frozen result:** `72283a8b2c043b66a832a0e34b78028eb7308e02`  
**Protocol freeze:** `341b9186d125e9fcb687cc2635dd97c13ff77fe4`  
**Original protected final holdout:** SEALED

## 1. What V49 is

V49 is a non-parametric low-shot transfer policy for completing an unseen interaction-context mutation landscape from measured sibling/context landscapes plus a small calibration panel from the unseen context.

It is **not** a new transformer, GNN, diffusion model, or protein language model. The validated V49 core does **not** require GATv2, RFdiffusion, ProteinMPNN, or ESM-2. Earlier uses of those components belong to the research history and negative/diagnostic evidence, not the validated core.

The central decision is whether partner-sequence similarity is trustworthy enough to influence transfer in the present regime. That decision is made from outer-training/source contexts only. If the sequence channel is not supported, V49 returns the matched experimental-only calibrated-transfer predictor exactly.

## 2. Problem formulation

For a mutable object, let each source context `s in S` have a matched mutation-response vector

`y_s = [y_s(m_1), ..., y_s(m_M)]`.

For an unseen target context `t`, only a small calibration subset `A` is revealed. The disjoint remainder `E` is the evaluation set. Contexts may also have partner sequences `q_s` and `q_t`.

Forbidden during selection/gating/tuning: `y_t[E]`.

The validated development systems use full proteins. The independent cyclin/SCAPER confirmation uses a short docking motif as the mutable object and is therefore treated as orthogonal motif-level policy evidence rather than identical-domain replication.

## 3. Experimental-only expert: ACST / SIMPLE_SELECTOR

The frozen ACST matching family uses **centered** calibration MSE. For each source,

`d_ACST(t,s) = mean_{m in A} (((y_t(m)-mean(y_t[A])) - (y_s(m)-mean(y_s[A])))^2)`.

The frozen experimental-only family contains:

- source consensus;
- nearest calibrated source;
- KNN source averaging with `k in {2,3,5,10}`;
- softmax calibration weighting with scales `{0.1,1,10,100}`;
- ridge combination with `lambda in {0.01,0.1,1,10,100}`.

Candidate selection is leave-one-source-context-out inside the outer-training contexts using the frozen primary Spearman metric.

## 4. Sequence-calibrated expert: SACT

Use normalized unit-cost Levenshtein distance

`d_seq(i,j) = Lev(q_i,q_j) / max(|q_i|, |q_j|)`.

The frozen SACT implementation uses a distinct **raw / uncentered** calibration MSE,

`d_SACT(t,s) = mean_{m in A} (y_t(m)-y_s(m))^2`.

For one SACT candidate `(tau,beta)`, define

`log w_s = -d_SACT(t,s)/tau - beta*d_seq(t,s)`

and normalize with a stable softmax. Then

`y_hat_t = sum_s w_s y_s`.

Frozen grid:

- `tau in {0.1,1,10,100}`
- `beta in {0,0.5,1,2,4,8,16}`.

`beta > 0` means sequence information actively affects source weighting.

**Implementation note:** ACST and SACT intentionally retain their historically frozen calibration-distance semantics. The standalone reference module `src/v49_ra_sact_reference.py` regression-locks this exact behavior against the archived V25/V36/V49 scorers. Unifying centered and raw calibration distances would define a new method version and is not permitted under V49.

## 5. Training-only reliability gate

For each outer fold or independent target test, using source/training contexts only:

1. build pairwise sequence distance matrix `D_seq`;
2. build pairwise response-landscape distance `D_land = 1 - Spearman(y_i,y_j)`;
3. correlate upper triangles with Spearman `rho`;
4. run a one-sided Mantel permutation test with 5,000 permutations;
5. use `alpha = 0.05`;
6. sequence transfer is eligible iff `rho > 0` and `p_one_sided < 0.05`.

Frozen development seed: `20261010 + fold_index`. Frozen independent-confirmation gate seed: `20261010`.

The gate never sees target evaluation outcomes.

## 6. Final policy

### Gate ineligible

Return the matched ACST/SIMPLE_SELECTOR prediction exactly:

`RA-SACT(t) = ACST(t)`.

### Gate eligible

Run training-only inner selection over the union of ACST and SACT candidates. Use SACT only if its best inner score is **strictly greater** than the best ACST inner score. Exact ties resolve to ACST.

Thus sequence information must pass two barriers:

1. source-only statistical eligibility;
2. training-only predictive usefulness versus ACST.

## 7. Pseudocode

```text
INPUT:
    complete/matched source landscapes Y_source
    source context sequences Q_source
    target context sequence q_target
    small target calibration panel (A, y_target[A])

SOURCE-ONLY GATE:
    D_seq  <- pairwise normalized sequence distances among sources
    D_land <- 1 - pairwise Spearman(source landscapes)
    rho,p  <- one-sided Mantel(D_seq, D_land, 5000 permutations)

ACST <- choose experimental-only candidate by
        leave-one-source-context-out inner Spearman

IF NOT (rho > 0 AND p < 0.05):
    return ACST prediction

SACT <- choose (tau,beta) by
        leave-one-source-context-out inner Spearman,
        using frozen raw calibration MSE plus sequence distance

IF inner_score(SACT) > inner_score(ACST):
    return SACT prediction
ELSE:
    return ACST prediction
```

## 8. Frozen empirical behavior

### JUN/bZIP: sequence-helpful regime

- RA-SACT macro Spearman: `0.6309003078546662`
- ACST: `0.6152611201673314`
- difference: `+0.015639187687334796`
- paired 95% CI: `[0.008127862951971208, 0.02395283411347964]`
- wins: `34/52`
- gate eligible: `6/6`
- sequence-aware expert selected: `6/6`

### MYO3 SH3: sequence-harmful full-protein regime

- RA-SACT: `0.7661099865047234`
- SIMPLE_SELECTOR: `0.7661099865047234`
- gate eligible: `0/4`
- exact fallback equality: PASS
- historical always-on SACT: `0.7587466261808367` expected / `0.7587466261808368` reproduced

### Independent cyclin/SCAPER: orthogonal fallback confirmation

Prospectively frozen before Supplementary Data 4 outcome access:

- target: `B3`
- source contexts: ten other human cyclins
- complete all-context substitutions: `245`
- calibration/evaluation: `12 / 233`
- source-only gate: `rho=0.0737910139`, `p=0.2881423715`, ineligible
- selected family: ACST `FULL_RIDGE(lambda=100)`
- RA-SACT/ACST Spearman: `0.8579108844`
- best SACT Spearman: `0.7843338153`
- exact RA-SACT = ACST prediction equality: PASS
- conservative residue-position block 95% CI for RA-SACT Spearman: `[0.7009344892,0.9147948672]`
- workflow run: `38139315394`
- protected original holdout opened: false
- post-hoc tuning: false

This independently confirms the protective/fallback behavior. It does not supply a second positive sequence-aware gain.

## 9. Mechanism interpretation

Frozen ablations and independent evidence show:

- in JUN, sequence-aware transfer accounts for most of the gain; sequence-only reaches `0.6285874740`, while calibration-only reaches `0.6128066686`;
- in SH3, always-on SACT is worse than the experimental-only fallback by `-0.0073633603`, 95% CI `[-0.0116776316,-0.0031207827]`;
- sequence-only is worse by `-0.0098220310`, 95% CI `[-0.0182651189,-0.0011470985]`;
- in independent cyclin/SCAPER, the gate rejected sequence transfer before outer scoring and the rejected SACT expert scored substantially below the selected ACST path;
- the value of RA-SACT is therefore not universal sequence superiority but conservative regime adaptation and exact fallback.

## 10. Architecture identity / component boundary

Validated core:

- measured source landscapes;
- sparse target calibration;
- ACST/SIMPLE_SELECTOR family with centered calibration matching;
- normalized partner-sequence distance;
- SACT weighted transfer with raw calibration matching;
- training-only reliability gate;
- conservative expert selection and exact fallback.

Reference implementation:

- `src/v49_ra_sact_reference.py`
- `tests/test_v49_ra_sact_reference.py`

Not in validated V49 core:

- ESM-2;
- GATv2;
- RFdiffusion;
- ProteinMPNN;
- structure-generation or binder-generation modules.

## 11. Paper-facing claim

Use the name:

**RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion**.

Recommended method claim:

> RA-SACT combines complete mutation landscapes from related interaction contexts with a small calibration panel from an unseen context, while a training-only reliability gate admits partner-sequence-informed transfer only when source data support that relationship and otherwise returns the matched experimental-only calibrated-transfer predictor exactly.

Recommended evidence framing:

> The frozen policy retains a significant sequence-aware gain in JUN/bZIP, avoids demonstrated negative transfer in MYO3 SH3, and prospectively reproduces the conservative fallback on an independent non-sensitive cyclin-docking landscape where the rejected sequence-aware expert performs worse.

This is a narrow formulation/policy claim. It is not a claim of a new mathematical primitive or worldwide-first method.
