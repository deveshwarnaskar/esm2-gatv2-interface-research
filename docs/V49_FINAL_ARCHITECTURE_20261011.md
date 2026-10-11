# V49 RA-SACT — final validated development architecture

**Name:** Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT)  
**Status:** frozen V49 development architecture; V49 R1 PASS; prospectively confirmed protective fallback on Rockefeller C144; historical SACT implementation discrepancy disclosed and audited.  
**Architecture search status:** STOP. No V50 is justified by current evidence.  
**Protected original PINDER holdout:** SEALED.

## 1. What V49 actually is

V49 is a **non-parametric low-shot transfer architecture/policy for completing an unseen interaction-context mutation landscape**.

It is not a new transformer, GNN, diffusion model, or protein language model. The validated V49 path does **not** require GATv2, RFdiffusion, ProteinMPNN, or ESM-2. Earlier ESM-2/GATv2/structure experiments belong to the research history and negative/diagnostic evidence, not to the final validated core.

The central engineering decision is whether an auxiliary partner-sequence prior is safe to use for the current transfer regime. That decision is made from outer-training/source contexts only. If the sequence prior is not supported, V49 returns the experimental-only calibrated-transfer predictor exactly.

## 2. Inputs

For one mutable protein, let there be source interaction contexts/partners `s in S` with complete or matched-complete mutation-response vectors

`y_s = [y_s(m_1), ..., y_s(m_M)]`.

For a new target context `t`, expose only a small calibration subset `A` of mutations with measured outcomes `y_t[A]`. The task is to predict/rank the disjoint remainder `E`.

When available, each context also has a partner amino-acid sequence `q_s`, including target `q_t` for the sequence-aware expert.

Target evaluation outcomes `y_t[E]` are forbidden from model selection, gating, calibration design, or hyperparameter selection.

## 3. Experimental-only expert: ACST

The source contexts are compared with the target using only the sparse calibration panel.

For centered calibration MSE:

`d_cal_centered(t,s) = mean_{m in A} ((y_t(m)-mean(y_t[A])) - (y_s(m)-mean(y_s[A])))^2`.

The frozen ACST/SIMPLE_SELECTOR candidate family contains:

- consensus source mean;
- nearest calibrated source;
- KNN source average with `k in {2,3,5,10}`;
- softmax calibration weighting with scale `{0.1,1,10,100}`;
- full ridge combination with `lambda in {0.01,0.1,1,10,100}`.

The candidate is selected **inside the outer-training contexts only** by leave-one-training-context-out pseudo-target evaluation using the frozen primary Spearman metric.

This is the robust general core.

## 4. Sequence-calibrated expert: SACT

For context sequences `q_i` and `q_j`, use normalized unit-cost Levenshtein distance

`d_seq(i,j) = Lev(q_i,q_j) / max(|q_i|, |q_j|)`.

### 4.1 Preregistered/canonical V49 formula

The V49 freeze describes one SACT candidate `(tau,beta)` as

`log w_s = -d_cal_centered(t,s)/tau - beta*d_seq(t,s)`

followed by a numerically stable softmax over sources, with

`y_hat_t = sum_s w_s y_s`.

The preregistered grid is:

- `tau in {0.1, 1, 10, 100}`
- `beta in {0, 0.5, 1, 2, 4, 8, 16}`.

`beta > 0` means the partner-sequence prior is actively influencing source weights. `beta = 0` removes the sequence term.

### 4.2 Historical executable fidelity note

The historical development scripts are **not byte-equivalent to that single prose formula in every system**. This was discovered after the V49 result and is preserved transparently rather than repaired post hoc.

- **JUN/bZIP historical V36/V49 execution:** uses an uncentered/raw support MSE,
  `d_cal_raw(t,s) = mean_{m in A}(y_t(m)-y_s(m))^2`,
  with `log w_s = -d_cal_raw/tau - beta*d_seq`.
- **MYO3 SH3 historical V37 execution:** uses the centered V26 calibration MSE but treats the first grid coordinate as a multiplier `kappa`,
  `log w_s = -kappa*d_cal_centered - beta*d_seq`.
- **Prospective Rockefeller execution:** uses the centered calibration MSE and the preregistered divisor form,
  `log w_s = -d_cal_centered/tau - beta*d_seq`.

A post-hoc protocol-fidelity audit evaluated the literal centered/divisor JUN formula while holding all folds, grids, gates, tie rules and metrics fixed. It changed every JUN target prediction but **all four frozen JUN R1 decision checks still passed**. Historical development numbers therefore remain reported as executed, while the literal-freeze result is reported as a sensitivity audit rather than substituted after outcome access.

For SH3, the SACT parameterization mismatch cannot change final V49 predictions because the source-only gate is ineligible in all four folds and V49 returns the experimental-only predictor exactly.

## 5. Training-only regime gate

V49 does not assume that partner sequence similarity predicts mutation-landscape similarity.

For each outer fold, using **only outer-training/source contexts**:

1. Construct `D_seq(i,j) = d_seq(i,j)`.
2. Construct response-landscape distance
   `D_land(i,j) = 1 - Spearman(y_i, y_j)`.
3. Take the upper triangles of the two matrices.
4. Compute their Spearman correlation `rho`.
5. Run a one-sided Mantel permutation test by jointly permuting source labels in `D_seq`.
6. Use exactly 5,000 permutations.
7. Use `alpha = 0.05`.
8. Sequence transfer is eligible iff `rho > 0` and `p_one_sided < 0.05`.

Development-fold deterministic seed: `20261010 + fold_index`.

This gate never sees the held-out target's evaluation outcomes. In V49 development it also does not use held-out target calibration outcomes to decide global sequence eligibility.

## 6. Final policy

The final predictor is deliberately conservative.

### Gate INELIGIBLE

Run the exact matched ACST/SIMPLE_SELECTOR training-only selector and return its prediction.

`RA-SACT(t) = ACST(t)`

This equality is required, not approximate blending.

### Gate ELIGIBLE

Run training-only inner model selection over the union of:

- the matched ACST candidate family; and
- the frozen system-specific SACT candidate implementation/grid used by that evaluation.

Use SACT only if its best inner score is **strictly greater** than the best ACST inner score. Exact ties resolve to ACST.

Therefore sequence information needs to pass two barriers:

1. source-only statistical eligibility;
2. training-only predictive usefulness relative to ACST.

For any new prospective implementation, the paper-facing canonical SACT definition is the centered/divisor formula in Section 4.1 unless a new protocol explicitly freezes something else before outcome access.

## 7. Pseudocode

```text
INPUT:
    complete source landscapes Y_source
    source partner sequences Q_source
    target sequence q_target
    small target calibration panel (A, y_target[A])

SOURCE-ONLY GATE:
    D_seq  <- pairwise normalized sequence distances among sources
    D_land <- 1 - pairwise Spearman(source landscapes)
    rho,p  <- one-sided Mantel(D_seq, D_land, 5000 permutations)

ACST <- choose experimental-only candidate by
        leave-one-source-context-out inner Spearman

IF NOT (rho > 0 AND p < 0.05):
    return ACST prediction

SACT <- choose the preregistered/frozen SACT candidates by
        leave-one-source-context-out inner Spearman

IF inner_score(SACT) > inner_score(ACST):
    return SACT prediction using target calibration + target sequence
ELSE:
    return ACST prediction
```

Historical development reproductions must use their archived system-specific executable definitions described in Section 4.2 rather than silently substituting the canonical prose formula.

## 8. Architecture diagram

```mermaid
flowchart TD
    S[Complete sibling/context mutation landscapes] --> G1[Source-only landscape distances]
    Q[Partner sequences] --> G2[Source-only sequence distances]
    G1 --> G[Mantel reliability gate]
    G2 --> G
    C[Small calibration panel from unseen target] --> A[ACST inner selector]
    S --> A
    G -->|ineligible| A
    C --> B[SACT inner selector]
    S --> B
    Q --> B
    G -->|eligible| U{Best inner SACT > best inner ACST?}
    A --> U
    B --> U
    U -->|yes| P1[Sequence-calibrated weighted source landscape]
    U -->|no / tie| P2[Exact experimental-only ACST prediction]
    G -->|ineligible| P2
    P1 --> O[Predict unseen remainder of target landscape]
    P2 --> O
```

## 9. What is selected vs learned

V49 does not fit a large neural network.

Per outer training set it selects:

- whether the sequence channel is statistically eligible;
- the best ACST candidate;
- if eligible, the best frozen SACT candidate;
- final expert family under the conservative union rule.

The only target-specific information used at inference is the preregistered sparse calibration panel plus target partner sequence when SACT is permitted.

This makes V49 computationally light, auditable, and directly tied to the experimental access regime.

## 10. Empirical evidence

### JUN/bZIP — sequence-helpful regime

Historical executed V49 evidence:

- 52 partner contexts; 294 complete mutation features.
- 12 calibration mutations; 282 disjoint evaluation mutations.
- gate eligible: `6/6` folds.
- sequence-aware expert selected: `6/6` folds.
- historical executable RA-SACT Spearman: `0.6309003078546662`.
- ACST Spearman: `0.6152611201673314`.
- paired improvement 95% CI: `[0.008127862951971208, 0.02395283411347964]`.
- RA-SACT wins: `34/52` held-out partner identities.

Literal freeze-wording sensitivity audit, using centered V25 calibration MSE with the same frozen gate/grid/selection rules:

- RA-SACT Spearman: `0.629514616248405`.
- mean improvement over ACST: `+0.014253496081073654`.
- paired 95% CI: `[0.005548240317925561, 0.023189010553510737]`.
- wins: `36/52`.
- gate eligible and sequence expert selected: `6/6` folds.
- all four frozen JUN R1 checks: **PASS**.
- byte-identical predictions relative to historical executable: `0/52`.

Thus the implementation discrepancy is real, but the JUN pass/fail conclusion is robust to the literal preregistered centered formulation.

### MYO3 SH3 — sequence-harmful regime

- 8 partner contexts; frozen four outer folds.
- target calibration: 19 AA measurements at one anchor site; 52 disjoint evaluation sites.
- gate ineligible: `4/4` folds.
- RA-SACT exactly equals V26 SIMPLE_SELECTOR.
- Spearman: `0.7661099865047234`.
- historical always-on V37 SACT: approximately `0.758747`, i.e. worse than the simple calibrated selector.
- V37's first SACT coordinate is a calibration multiplier rather than the divisor form written generically in the V49 freeze; because the gate is ineligible in all folds, this does not alter final V49 SH3 predictions.

### Rockefeller SARS-CoV-2 RBD antibody escape — prospective external context

- seven qualified antibody contexts; target chosen pre-outcome as `C144`.
- six complete source contexts.
- target calibration labels: `19`.
- evaluation: `1,927` mutations over `174` RBD positions.
- source-only gate: `rho=-0.007142857142857141`, `p=0.40931813637272546`, so ineligible.
- selected expert: ACST `KNN(k=2)`.
- RA-SACT Spearman: `0.41087443383105116`.
- RBD-position block bootstrap 95% CI: `[0.33157029755668427, 0.48830304759308873]`.
- RA-SACT equals ACST exactly because the gate rejected sequence transfer.
- prospective scorer uses the centered/divisor SACT definition but SACT was not selected.
- no post-score tuning.

## 11. Reproducibility evidence for the implementation audit

Canonical successful JUN consistency audit:

- Actions run `38138146294`;
- job `114466197681`;
- artifact `v49-jun-centering-consistency-audit`;
- artifact ID `11702212245`;
- artifact SHA-256 `4f90dc7902038717ef340100b9e46819efbf62551706c02b0ab84472450d6c25`;
- committed summary `results/v49_jun_centering_consistency_20261011/summary.json`;
- interpretation `docs/V49_PREREG_IMPLEMENTATION_CONSISTENCY_AUDIT_20261011.md`.

The historical freeze and historical scorers were not rewritten.

## 12. What the architecture proves and does not prove

The current evidence supports this statement:

> sparse calibration can transfer information from sibling/context mutation landscapes, and a source-only reliability rule can preserve a sequence-aware gain when partner sequence is informative while refusing the sequence channel in regimes where that relationship is unsupported.

It does **not** prove:

- that sequence transfer is universally superior;
- that V49 beats ACST on every external system;
- that V49 contains a newly invented mathematical primitive;
- that one byte-identical SACT parameterization was used across all historical development systems;
- that GATv2, ESM-2 or RFdiffusion are validated components of this final path;
- worldwide novelty.

## 13. Final paper-facing name and claim

Use **RA-SACT: Regime-Adaptive Sequence-Calibrated Transfer for Low-Shot Partner-Specific Mutation-Landscape Completion**.

Recommended one-sentence method claim:

> RA-SACT uses complete mutation landscapes from related interaction contexts and a small calibration panel from an unseen context, while a training-only reliability gate admits partner-sequence-informed transfer only when source data support that relationship and otherwise returns the matched experimental-only calibrated-transfer predictor exactly.

The novelty claim should be restricted to the full access regime + conservative reliability policy + controlled cross-regime evidence, subject to the separate exact-mechanism literature audit. Historical implementation discrepancies must remain disclosed as reproducibility limitations rather than silently normalized after outcome access.
