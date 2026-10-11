# V49 RA-SACT evidence table

This file separates validated development evidence, mechanism ablations, prior negative checkpoints, and still-missing evidence. The original protected final holdout remains sealed.

## Core evidence

| Evidence | Regime | Comparison | Result | Uncertainty / selection | Interpretation |
|---|---|---|---:|---|---|
| V49 R1 | JUN/bZIP | RA-SACT vs ACST | `0.6309003079` vs `0.6152611202` Spearman | delta `+0.0156391877`; 95% CI `[+0.0081278630,+0.0239528341]`; wins `34/52`; gate `6/6`; SACT selected `6/6` | sequence-aware transfer is useful in this regime |
| V49 R1 | MYO3 SH3 | RA-SACT vs SIMPLE_SELECTOR | both `0.7661099865` | gate ineligible `4/4`; exact prediction equality | gate removes the historical negative-transfer failure |
| Historical V37 | MYO3 SH3 | always-on SACT vs SIMPLE_SELECTOR | `0.7587466262` vs `0.7661099865` | frozen reproduction exact to `1e-12` | always-on sequence transfer is harmful here |

## Frozen mechanism ablation

### JUN

| Arm | Macro Spearman | Difference vs ACST | 95% CI vs ACST |
|---|---:|---:|---|
| RA-SACT | `0.6309003079` | `+0.0156391877` | `[+0.0081278630,+0.0239528341]` |
| Always-on SACT | `0.6309003079` | same as RA-SACT | same frozen predictions |
| Regime gate removed | `0.6309003079` | same as RA-SACT | same frozen predictions |
| Sequence only | `0.6285874740` | `+0.0133263538` | `[+0.0046957825,+0.0222247603]` |
| Experimental-only ACST | `0.6152611202` | reference | — |
| Calibration only | `0.6128066686` | `-0.0024544515` | `[-0.0081881812,+0.0038984429]` |
| Consensus | `0.6127009802` | — | — |

Mechanism reading: most of the JUN advantage is associated with the sequence channel. The regime gate is behaviorally inactive in JUN because all frozen folds pass and select SACT.

### SH3

| Arm | Macro Spearman | Difference vs experimental-only | 95% CI vs experimental-only |
|---|---:|---:|---|
| RA-SACT | `0.7661099865` | `0` | exact equality |
| Experimental-only SIMPLE_SELECTOR | `0.7661099865` | reference | — |
| Regime gate removed | `0.7648954116` | `-0.0012145749` | `[-0.0028424426,+0.0003205128]` |
| Calibration only | `0.7599612011` | — | — |
| Always-on SACT | `0.7587466262` | `-0.0073633603` | `[-0.0116776316,-0.0031207827]` |
| Consensus | `0.7576501350` | — | — |
| Sequence only | `0.7562879555` | `-0.0098220310` | `[-0.0182651189,-0.0011470985]` |

Mechanism reading: SH3 demonstrates negative transfer from the sequence channel and supports the need for conservative fallback.

## Frozen R1 integrity checklist

All ten frozen conditions passed in GitHub Actions run `38077871933`:

1. historical reference metrics reproduce — **PASS**
2. calibration/evaluation geometry unchanged — **PASS**
3. source and sequence integrity — **PASS**
4. protected final holdout sealed — **PASS**
5. JUN sequence gate eligible in at least `4/6` folds — **PASS (`6/6`)**
6. JUN sequence-aware expert selected in at least `4/6` folds — **PASS (`6/6`)**
7. JUN RA-SACT minus ACST bootstrap lower bound above zero — **PASS**
8. JUN RA-SACT beats ACST on at least `31/52` targets — **PASS (`34/52`)**
9. SH3 sequence gate ineligible in all four folds — **PASS (`4/4`)**
10. SH3 exact SIMPLE_SELECTOR reproduction — **PASS**

The historical V37 repair was verification-only. It corrected the reference operator from the current tau semantics to the historical kappa semantics and did not change any V49 prediction, gate, fold, calibration budget, metric, threshold, candidate grid, bootstrap, or outer outcome.

## Strong neighboring baselines / prior art to compare against in the paper

These are methodological comparators, not all directly runnable matched-data baselines:

| Method | What it establishes | Why it does not subsume the validated V49 experiment |
|---|---|---|
| ProteinNPT | label-scarce non-parametric / multi-task protein property prediction | does not instantiate the same fixed-mutable-protein, unseen-partner, sibling-landscape + tiny-calibration policy |
| METALIC | meta-learning/in-context adaptation to unseen fitness tasks | learns a global meta-model across heterogeneous tasks, rather than direct sibling-context landscape transfer with source-only reliability fallback |
| PRIMO | few-shot unseen-assay adaptation with in-context/test-time training | different learned cross-assay transformer regime; no exact sibling-landscape reliability-switch formulation identified |
| FSFP | PLM adaptation from tens of target labels | adapts a PLM rather than transferring complete sibling-context landscapes |
| multi-source DMS transfer (Cell Systems 2023) | cross-protein transfer from multiple DMS sources | source tasks are diverse proteins rather than sibling interaction contexts for one mutable protein |
| SynFit | joint multi-objective / multi-assay fitness prediction | jointly models available objectives; does not match the held-out-partner + tiny-calibration completion policy found here |
| Pro-Maya | collaborative filtering for mutation effects | establishes old prior art for collaborative filtering; different target/access regime |

## Independent confirmation status

A non-sensitive, genuinely independent confirmation satisfying the same fixed-protein / multiple sibling-context / unseen-context / sparse-calibration geometry has **not** yet been established on this safe publication branch.

BindingGYM was screened outcome-blind and failed eligibility before outcome inspection because no eligible family satisfied the required shared mutable-reference geometry across at least three contexts. It therefore supplies neither positive nor negative performance evidence.

SH3 is part of the frozen V49 development/protection protocol and must not be described as independent external validation.

## Evidence-strength conclusion

What is supported now:

- V49 R1 is integrity-verified and reproducible;
- sequence-aware transfer adds significant rank information in JUN;
- always-on sequence transfer significantly hurts in SH3;
- the frozen training-only gate preserves the helpful regime and exactly recovers the stronger experimental-only fallback in the harmful regime;
- ablations support the intended mechanism without post-hoc tuning or holdout opening.

What is still missing for a strong publication-ready claim:

- at least one genuinely independent, non-sensitive family/dataset satisfying the same access regime and frozen before outer scoring.