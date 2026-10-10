# V48 protected final-holdout preregistration skeleton — 2026-10-10

**STATUS: SKELETON ONLY. THE PROTECTED FINAL HOLDOUT MUST REMAIN SEALED.**

This checkpoint exists to prevent the final project confirmation from becoming another model-selection round. It defines the fields that must be frozen **after R1 (V42) and R2 (V44) resolve, but before any protected final-holdout value is read or scored**.

V48 does not select an architecture, does not identify a preferred unresolved branch, and does not access final-holdout data.

## 1. Preconditions for converting this skeleton into an executable freeze

Every item below must already be committed in GitHub:

- [ ] R1 / V42 has a frozen PASS or FAIL result.
- [ ] R2 / V44 has a frozen result or documented scientific abort.
- [ ] the stop rules in `docs/FINAL_EVIDENCE_AND_STOP_CONDITIONS_20261010.md` have been applied without exception.
- [ ] one final development method family has been selected.
- [ ] exact final implementation commit SHA is known.
- [ ] exact preprocessing/data contract is known.
- [ ] exact target-label/calibration budget is known.
- [ ] exact training-only selection rule or fixed hyperparameters are known.
- [ ] exact primary baseline is known.
- [ ] exact primary/secondary metrics are known.
- [ ] exact uncertainty procedure is known.
- [ ] exact final-holdout success/failure interpretation is known.
- [ ] no protected final-holdout outcome has been inspected for any of the above choices.

If any box is unresolved, the protected final holdout remains sealed.

## 2. Fields that must be frozen

The corresponding machine-readable template is:

`configs/v48_final_holdout_preregistration.template.json`

It must be copied to a new immutable result-specific freeze file only after R1/R2 resolve. The completed freeze must record:

### Identity

- final architecture / method name;
- exact implementation branch;
- exact implementation commit SHA;
- exact parent evidence checkpoints used to justify selection;
- explicit statement that the final holdout was not used for selection.

### Data and provenance

- final-holdout dataset identifier(s);
- immutable source commit / DOI / object hashes;
- exact cohort inclusion/exclusion rules;
- exact sequence/structure/mutation identity mapping;
- exact preprocessing code SHA;
- exact transformed-input hashes where practical.

These identifiers may be filled from previously established repository metadata, but **outcome values may not be read while filling the freeze**.

### Access regime

- what source/sibling/context information is available;
- exactly how many target-specific calibration labels are exposed;
- deterministic or training-only calibration selection rule;
- explicit calibration/evaluation disjointness rule;
- whether any sequence/structure/PLM auxiliary channel is permitted;
- fallback behavior if an auxiliary channel is rejected by a frozen gate.

### Model selection

The final holdout must not perform model selection.

Therefore one of the following must be frozen:

1. fixed hyperparameters chosen entirely from development evidence; or
2. a training-only inner-selection algorithm whose candidate grid is itself frozen and which never reads protected evaluation labels.

The freeze must state which case applies.

### Baselines

At minimum freeze:

- primary matched-access baseline;
- zero-target baseline if scientifically applicable;
- any historical comparator required to interpret the final claim.

No baseline may receive less target information than the candidate unless that lower-access comparison is explicitly secondary.

### Metrics

Freeze one primary metric and its direction before scoring.

Potential examples from development work include:

- Spearman rank correlation;
- centered RMSE for effect magnitude;
- top-k overlap/enrichment.

Do not change the primary metric after observing the protected result.

### Statistical procedure

Freeze:

- resampling unit (partner/context/family/position etc.);
- number of bootstrap/permutation repetitions;
- random seed;
- paired comparison definition;
- confidence level;
- handling of ties/missing values;
- macro-averaging rule.

The resampling unit must correspond to the actual generalization claim. Mutation-level resampling must not be mislabeled as partner-level generalization.

### Final interpretation rule

The final-holdout result must be classed prospectively as one of:

- `FINAL_CONFIRMATION_PASS`
- `FINAL_CONFIRMATION_INCONCLUSIVE`
- `FINAL_CONFIRMATION_FAIL`
- `FINAL_CONFIRMATION_ABORT_INTEGRITY`

Exact numerical criteria must be filled before release.

An unfavorable scientific result is **not** an integrity abort and cannot trigger retuning.

## 3. One-shot execution rule

After the completed freeze is committed:

1. record its commit SHA;
2. verify repository working tree / workflow source matches that SHA;
3. execute the protected final-holdout workflow once;
4. save raw outputs before interpretation;
5. compute only preregistered metrics/tests;
6. commit all results, including failures;
7. do not modify the architecture, budget, metric, baseline, or threshold based on the result.

A rerun is allowed only for a documented implementation/infrastructure/integrity failure that does not reveal or depend on scientific outcome values. Any rerun must preserve the frozen scientific choices exactly.

## 4. What happens after the one-shot result

### If PASS

- freeze the method as the final reported development architecture;
- generate manuscript tables/figures from committed evidence;
- retain all negative V19–Vxx checkpoints as development history / ablation evidence;
- make only the narrow novelty claim supported by V47 and the final data.

### If INCONCLUSIVE or FAIL

- report it honestly;
- do not reopen architecture search using the protected holdout;
- frame the paper around the strongest development evidence plus the failed/inconclusive independent confirmation;
- any future architecture work belongs to a new study with a new untouched confirmation set.

### If ABORT_INTEGRITY

- document the exact integrity defect;
- repair only that defect;
- prove that scientific choices are unchanged;
- then rerun the same frozen protocol.

## 5. Explicit forbidden actions

Before and after release, do not:

- inspect protected outcome distributions to choose a metric;
- choose calibration mutations using protected outcomes;
- alter target-label budget after seeing performance;
- expand/shrink candidate grids after seeing final scores;
- switch between ACST/SACT/CCRC/etc. using final-holdout performance;
- redefine cohort membership to improve results;
- silently remove difficult partners/contexts/mutations;
- change bootstrap unit/seed/threshold to obtain significance;
- call a failed scientific result an implementation error without evidence;
- claim mathematical novelty for established KNN/ridge/collaborative-filtering/PLM components.

## 6. V48 completion criterion

This skeleton itself is complete when:

- the template exists;
- an automated validator rejects incomplete or scientifically unsafe freezes;
- tests verify that unresolved placeholders and prohibited final-holdout model-selection fields cannot pass validation;
- no final-holdout data have been accessed.

A later branch must create the actual filled preregistration **only after R1/R2 are resolved**.
