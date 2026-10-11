# V49 RA-SACT evidence table

This file separates validated development evidence, frozen mechanism ablations, independent evidence-closure attempts, and prior-art boundaries. The original protected final holdout remains sealed.

## Core evidence

| Evidence | Regime | Comparison | Result | Uncertainty / selection | Interpretation |
|---|---|---|---:|---|---|
| V49 R1 | JUN/bZIP | RA-SACT vs ACST | `0.6309003079` vs `0.6152611202` Spearman | delta `+0.0156391877`; 95% CI `[+0.0081278630,+0.0239528341]`; wins `34/52`; gate `6/6`; SACT selected `6/6` | sequence-aware transfer is useful in this regime |
| V49 R1 | MYO3 SH3 | RA-SACT vs SIMPLE_SELECTOR | both `0.7661099865` | gate ineligible `4/4`; exact prediction equality | gate removes the historical negative-transfer failure |
| Historical V37 | MYO3 SH3 | always-on SACT vs SIMPLE_SELECTOR | `0.7587466262` vs `0.7661099865` | frozen reproduction exact to `1e-12` | always-on sequence transfer is harmful here |
| Independent confirmation | Cyclin/SCAPER, target B3 | RA-SACT vs ACST vs SACT | `0.8579108844` vs `0.8579108844` vs `0.7843338153` | gate `rho=0.0737910`, one-sided `p=0.2881424`, ineligible; RA=ACST exactly; position-block RA 95% CI `[0.7009345,0.9147949]` | prospectively confirms fallback/protection on an unrelated non-sensitive motif-level system |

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

## Independent evidence closure

### BindingGYM

Outcome-blind qualification failed before outcome inspection because no eligible family met the frozen shared-mutable-reference geometry. This is a qualification failure, not a negative performance result.

### KRAS

A new preregistered KRAS cycle required at least `3,000` exact finite substitutions shared across all six contexts. The first execution observed `2,797` and stopped before target calibration/model construction/outer scoring. The threshold was not relaxed. A later history audit also found prior KRAS work on branch `research/v28-kras-acst-independent-replication-20261010`, so KRAS would not have been genuinely untouched evidence for this package.

### Cyclin / SCAPER

The non-sensitive human cyclin docking dataset was frozen before Supplementary Data 4 was opened:

- preregistered mutable background: `SCAPER`;
- preregistered target: `B3`;
- source contexts: ten other cyclins;
- qualification threshold: at least `180` all-context finite single substitutions;
- observed: `245` complete substitutions;
- calibration: `12` source-only high-variance mutations;
- evaluation: `233` mutations over `13` positions;
- source-only gate: `rho=0.0737910139`, `p=0.2881423715`, ineligible;
- selected expert: ACST `FULL_RIDGE(lambda=100)`;
- RA-SACT/ACST Spearman: `0.8579108844`;
- SACT Spearman: `0.7843338153`;
- mutation-bootstrap RA 95% CI: `[0.8106223359,0.8921165536]`;
- conservative position-block RA 95% CI: `[0.7009344892,0.9147948672]`;
- RA-SACT equals ACST exactly, so matched delta and both paired bootstrap intervals are exactly zero.

Workflow run `38139315394`, job `114469698405`, artifact `11702445460`, digest `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d` all completed successfully.

This is independent evidence for the **fallback/protection policy**, not a second positive sequence-aware gain. Because the mutable object is a 13-residue docking peptide and canonical full-length partner sequences were used as the preregistered outcome-independent representation, it is best described as orthogonal motif-level confirmation rather than an identical full-protein replication.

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

The historical V37 repair was verification-only and did not alter any V49 scientific choice or prediction.

## Strong neighboring prior art

| Method | What it establishes | Why it does not subsume the validated V49 experiment |
|---|---|---|
| ProteinNPT | label-scarce non-parametric / multi-task protein property prediction | different access regime; no exact source-only reliability/fallback policy identified |
| METALIC | meta-learning/in-context adaptation to unseen fitness tasks | global meta-model across heterogeneous tasks rather than direct sibling-context transfer |
| PRIMO | few-shot unseen-assay adaptation | learned cross-assay transformer; no exact sibling-landscape reliability switch identified |
| FSFP | PLM adaptation from tens of labels | adapts a PLM rather than measured sibling landscapes |
| multi-source DMS transfer | transfer across multiple DMS sources | source tasks are diverse proteins rather than sibling interaction contexts for one mutable object |
| SynFit | joint multi-objective / multi-assay fitness prediction | joint objective modeling rather than the held-out-context + tiny-calibration policy |
| Pro-Maya | collaborative filtering for mutation effects | establishes collaborative filtering as prior art; different access regime |

## Evidence-strength conclusion

Supported now:

- V49 R1 is integrity-verified and reproducible;
- JUN provides significant positive sequence-aware evidence;
- SH3 demonstrates harmful always-on sequence transfer and exact frozen fallback;
- frozen ablations support the proposed mechanism;
- an independent non-sensitive cyclin/SCAPER test prospectively confirms the fallback/protection policy with no post-score tuning;
- the protected original holdout remains sealed.

Remaining limitations are about **generality and claim strength**, not a missing minimum evidence-closure experiment: the independent confirmation is motif-level and fallback-only, and there is not yet a second independent full-protein family where the sequence-aware branch activates and improves over ACST.
