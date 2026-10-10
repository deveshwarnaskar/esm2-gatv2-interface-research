# Final evidence matrix and stop conditions — 2026-10-10

**Purpose:** prevent open-ended architecture wandering and make the remaining project gates explicit. GitHub checkpoints, not chat memory, remain authoritative. The original protected final holdout remains **SEALED**.

## 1. What is already established

### A. Experimental low-shot transfer is a real signal

Across the post-V19 program, sparse target-specific calibration consistently contains useful information beyond a zero-target average in several systems. The strongest general interpretation is:

> a small calibration panel from a new interaction/context landscape can identify useful information in previously measured sibling/context landscapes and improve prediction of the unmeasured remainder.

This is the robust scientific core behind the ACST/simple-transfer family.

### B. Complex LLRC/SVD machinery is not required

V25/V26 showed that the earlier low-rank LLRC mechanism does not have a reliable advantage over much simpler adaptive calibrated transfer. Therefore LLRC/SVD complexity is not the preferred final explanation.

### C. Sequence anchoring can help, but only in the right regime

V36 SACT on JUN/bZIP is the strongest positive sequence-aware checkpoint:

- SACT Spearman: `0.630900`
- ACST: `0.615261`
- SACT - ACST: `+0.015639`
- 95% CI: `[+0.008128,+0.023953]`
- SACT wins: `34/52`
- sequence prior active: `6/6` folds
- frozen strict status: **PASS**

This proves that a partner-sequence prior can carry information beyond sparse calibration in a homologous bZIP regime.

### D. The V36 sequence mechanism is not universal

V37 SH3 strict replication failed:

- SACT-SH3: `0.758747`
- simple calibrated selector: `0.766110`
- SACT - simple: `-0.007363`
- 95% CI: `[-0.011678,-0.003121]`

V38 ESM-2 partner embeddings also failed to establish an SH3 upgrade:

- EACT: `0.763871`
- simple selector: `0.766110`
- EACT - simple: `-0.002239`
- 95% CI crosses zero.

V39 ParE3/ParD3 regime gating rejected the ESM-2 context prior in `36/36` outer contexts and safely fell back to exact ACST. Thus full-partner sequence/PLM similarity is a **regime-dependent optional signal**, not a universal architecture component.

### E. Mutation-space covariance is useful but not established as superior

V30 CCRC on SH3 produced the strongest matched one-panel SH3 point estimate in that series:

- CCRC: `0.772352`
- ACST: `0.766110`
- CCRC - ACST: `+0.006242`
- wins: `6/8`

But the paired 95% CI `[-0.000430,+0.013301]` crosses zero, so V30 is a formal strict-upgrade **FAIL**.

### F. Ranking and magnitude appear to prefer different estimators

V39 SPRT on JUN improved centered RMSE substantially but significantly reduced the preregistered rank metric relative to V36 SACT:

- SACT rank: `0.630900`
- SPRT rank: `0.626847`
- SPRT - SACT 95% CI: `[-0.006637,-0.001511]`
- centered RMSE: SPRT `0.123660` vs SACT `0.151706`

This is evidence for a possible rank/magnitude decomposition, but not permission to rescue V39 post hoc.

## 2. Independent EnvZ system status

### V43 mutation mapping

- pinned author mutation map resolved exactly;
- 1 WT + 1,140 missense + 60 stop variants = 1,201 total;
- S07/OmpR is missing 19 genuine missense variants;
- S08/RstA and S09/CpxR contain all 1,140;
- exact three-way common missense cohort = **1,121**;
- full-1,140 V43 qualification status: **FAIL**, correctly preserved.

### V45 endpoint qualification

A source-derived, machine-verified endpoint matrix now exists for exactly 1,121 physical mutations across OmpR, RstA and CpxR.

Frozen symmetric endpoint:

`mean_on(context, mutation) - mean_on(context, WT)`

where `mean_on` is the Gaussian-fit location on the log10 reporter-fluorescence axis.

Claim boundary:

- valid: mutation-to-reporter-response landscape completion;
- not valid: direct binding affinity;
- not valid: the paper's OmpR-normalized noncognate cross-talk score.

### V46 inference boundary

Because EnvZ has only three contexts, any future EnvZ result is an **independent three-context stress test**, not strong population-level evidence over arbitrary unseen partners. All three context-specific effects must be reported.

## 3. Novelty status

### Not novel / do not claim

- ESM-2 + GATv2;
- target-aware inverse folding;
- few-shot protein fitness prediction;
- sparse calibration from tens of labels;
- collaborative filtering / matrix completion;
- KNN / softmax source weighting;
- ridge stacking;
- PLM embeddings as context priors;
- multi-source DMS transfer;
- same-protein multi-assay learning;
- same-protein multi-binding-partner modeling;
- partner-aware interaction prediction;
- generic multi-objective fitness prediction.

### Potentially distinctive formulation

No exact collision has yet been identified for the full access regime:

> fixed mutable protein + complete sibling-partner mutation landscapes + previously unseen partner/context + tiny target-specific calibration panel + prediction of the remaining unseen partner-specific mutation landscape.

This is **not proof of worldwide novelty**. If it survives the remaining empirical gates, it is the narrow claim worth taking into manuscript-stage systematic review.

## 4. Remaining empirical gates

### Gate R1 — final regime-adaptive architecture

The reserved V42 direction should answer one question only:

> Can a training-only rule preserve the robust experimental-only transfer behavior when auxiliary sequence information is uninformative, while retaining the V36 JUN gain when sequence information is predictive?

A valid V42 successor must be frozen before outer scores and must not retune V36/V37/V38/V39 outcomes.

Promotion requires more than reproducing JUN; it must show that the added mechanism does not systematically damage the non-sequence regimes.

### Gate R2 — EnvZ independent stress test

Reserved V44 should use the V45 exact 1,121 complete-case endpoint and V46 inference limits.

It must freeze before scoring:

- target-label budget;
- calibration-selection rule;
- three leave-one-context-out splits;
- primary baseline;
- candidate family/grid;
- evaluation mutations;
- mutation-position block bootstrap if used;
- exact pass/fail language.

No score from EnvZ may be used to alter those choices after the fact.

## 5. Hard stop rules

### If V42 passes its prospectively frozen cross-regime gate

Freeze V42 as the final development architecture. Do **not** create V43-style arbitrary neural successors. Complete matched independent confirmation (including V44 if scientifically appropriate), then prepare the final protected-holdout protocol.

### If V42 fails

Do **not** restart open-ended architecture search.

Freeze the scientifically supported method family as:

> experimental low-shot calibrated transfer as the general core, with sequence anchoring treated only as a separately justified regime-specific option.

V36 remains a positive specialization result; V37/V38/V39 define its limits.

### If V44 EnvZ is positive

Use it as an independent three-context reporter-response stress-test success, under the V46 claim boundary. Do not inflate it into universal partner generalization.

### If V44 EnvZ is negative

Preserve the failure. Do not retune the EnvZ endpoint, complete-case cohort, calibration budget, or reporting metric on that checkpoint. The main evidence base remains JUN/SH3/ParE3-ParD3.

## 6. When the protected final holdout may be opened

Only after all of the following are committed:

1. final architecture/operator is fixed;
2. all preprocessing is fixed;
3. all hyperparameters or training-only selection rules are fixed;
4. all target-label budgets are fixed;
5. primary and secondary metrics are fixed;
6. statistical procedure and pass/fail interpretation are fixed;
7. exact checkpoint SHA is recorded;
8. an explicit statement confirms that no final-holdout result was used for model selection.

The protected holdout is then a **confirmation**, not another tuning set.

## 7. Definition of project completion

The research-discovery phase is complete when:

- R1 has a frozen PASS or FAIL;
- R2 has a frozen result or a documented scientific abort;
- the final method family is selected under the stop rules above;
- exact novelty/claim language is frozen conservatively;
- final-holdout protocol is committed before release;
- final confirmation is run once;
- tables, figures, ablations, negative checkpoints, code provenance and manuscript-ready architecture description are generated from committed results.

At that point, further architecture search is out of scope unless the final confirmation reveals an implementation/integrity error rather than an unfavorable scientific result.
