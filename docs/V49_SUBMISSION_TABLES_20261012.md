# V49 RA-SACT submission tables — 2026-10-12

These tables summarize already-frozen evidence. They do not introduce new scoring, tuning, dataset selection, or architecture changes.

## Table 1. Dataset and access geometry

| Evidence line | Mutable object / context family | Source contexts | Target/calibration access | Evaluation access | Evidence role |
|---|---|---:|---|---|---|
| JUN/bZIP | fixed mutable interaction landscape across bZIP partners | sibling partner landscapes | 12 target calibration mutations under frozen folds | disjoint held-out target remainder | sequence-helpful development regime |
| MYO3 SH3 | fixed mutable SH3 interaction landscape across 8 partners | sibling partner landscapes | frozen target calibration under 4 folds | disjoint held-out target remainder | negative-transfer/protection development regime |
| Cyclin/SCAPER | SCAPER docking-motif mutation landscape across 11 cyclins | 10 source cyclins | 12 source-selected B3 calibration variants | 233 disjoint B3 variants over 13 positions | prospective independent fallback/protection confirmation |
| KRAS retrospective | KRAS mutation landscape across 6 binding partners | 5 partners per fold | 19 source-selected calibration measurements | 333 disjoint measurements per held-out partner | retrospective cross-family stress test |

The original protected PINDER final holdout is outside these V49 selection/evaluation pathways and remained sealed.

## Table 2. Primary quantitative results

| Regime | RA-SACT | Matched experimental-only reference | Always/available SACT | Gate / routing | Main interpretation |
|---|---:|---:|---:|---|---|
| JUN/bZIP | `0.6309003079` | ACST `0.6152611202` | `0.6309003079` | eligible `6/6`; SACT selected `6/6` | sequence-aware transfer helps; RA−ACST `+0.0156391877`, 95% CI `[+0.0081278630,+0.0239528341]` |
| MYO3 SH3 | `0.7661099865` | SIMPLE_SELECTOR `0.7661099865` | `0.7587466262` | ineligible `4/4`; exact fallback | always-on sequence transfer is harmful; delta `-0.0073633603`, 95% CI `[-0.0116776316,-0.0031207827]` |
| Cyclin/SCAPER B3 | `0.8579108844` | ACST `0.8579108844` | SACT `0.7843338153` | `rho=0.0737910139`, `p=0.2881423715`; ineligible | prospective independent fallback/protection confirmation |
| KRAS retrospective | `0.7301910344` | ACST `0.7301910344` | `0.7319669789` | ineligible `0/6`; exact fallback `6/6` | retrospective conservative-routing stress test; SACT−ACST CI crosses zero |

All values are Spearman correlations unless otherwise stated.

## Table 3. Closest prior-art comparison and claim boundary

| Prior-art family / example | Established overlap | What RA-SACT must **not** claim | Narrow distinction retained for manuscript |
|---|---|---|---|
| ProteinNPT | label-scarce/non-parametric protein property prediction | first non-parametric or few-shot protein-fitness method | fixed mutable object with measured sibling-context landscapes and source-only reliability-controlled transfer |
| METALIC | support/query meta-learning for unseen protein-fitness tasks | first support-set adaptation method | direct sibling-landscape transfer plus exact experimental-only fallback rather than global meta-model adaptation |
| PRIMO | few-shot in-context/test-time adaptation | first few-shot unseen-assay method | source-only sequence/landscape reliability decision under sibling-context geometry |
| FSFP | minimal-wet-lab target adaptation with PLMs | first few-shot wet-lab adaptation | measured sibling-context transfer without PLM fine-tuning in the validated core |
| Multi-source DMS transfer | learning from multiple DMS datasets | first DMS transfer method | same mutable object, unseen interaction context, tiny calibration, disjoint remainder |
| SynFit / multi-objective protein fitness | same-protein multi-assay / multi-partner modeling | first multi-partner predictor | held-out new context with low-shot calibration plus conservative reliability routing |
| Collaborative filtering / matrix completion | prediction of unmeasured mutation effects from measured matrices | first matrix-completion protein method | source-only sequence-reliability eligibility combined with calibrated sibling-context transfer |
| Generic MoE / gating / negative-transfer literature | adaptive routing and source selection | first gating, MoE, reliability gate, or negative-transfer avoidance method | exact operational policy and access regime, not the generic primitive |
| 2026 TransE-MDTI | mutation-aware few-shot transfer | first mutation-aware transfer method | target is sibling interaction-context landscape completion, not mutation-sensitive DTI classification |
| 2026 Cerebra-Epistasis | low-N mutation-landscape/epistasis extrapolation | first landscape completion or low-N mutation prediction | context transfer across partners rather than unseen higher-order mutation combinations |

**Novelty wording:** `NARROW_ACCESS_REGIME_POTENTIALLY_DISTINCT; OPERATOR_LEVEL_NOVELTY_NOT_ESTABLISHED`.

## Supplementary negative-checkpoint map

| Checkpoint | Outcome | Why it remains in the record |
|---|---|---|
| Earlier Gate C | negative checkpoint | prevents rewriting history and demonstrates disciplined stopping |
| SH3 always-on sequence transfer | negative transfer | motivates conservative fallback and is reproduced exactly in frozen audit |
| First V49 frozen-ablation CI attempt | verification failure | traced to audit-helper transcription; preserved to distinguish infrastructure repair from science change |
| BindingGYM qualification | failed before outcome scoring | geometry criterion was not relaxed |
| KRAS pristine `>=3000` qualification | failed at `2797` | threshold was not relaxed; later KRAS use is explicitly retrospective |
| ATGL qualification | failed before target scoring | released codon-level data lacked the frozen author-defined amino-acid scalar required by protocol |
| Stricter exact-construct cyclin follow-up | failed before protected B3 scoring | exact assay-construct sequences were unavailable; canonical substitutions were forbidden by the stricter freeze |

## Reproducibility and provenance table

| Evidence | Frozen commit / run | Artifact / digest | Integrity note |
|---|---|---|---|
| V49 R1 integrity | run `38077871933` | repository workflow records | all 10 frozen conditions PASS; protected holdout sealed |
| Frozen mechanism ablation | head `763b054445b0ab2637a3a510a2aeadb9fe2642f3`, run `38112886403` | artifact `11691724459`; SHA-256 `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17` | all 10 reproduction/sealing checks PASS; no post-hoc tuning |
| SH3 reference equivalence | evidence head `15c062b67ed814e5d391546906e6316462195470`; workflow `38139415543` | artifact `11701488916`; SHA-256 `00ecb364143688ccac2224f143536e0493832b3d5bdf9fbeb943468784952d62` | byte-equal historical predictions on all 8 SH3 targets |
| Cyclin/SCAPER confirmation | run `38139315394`, job `114469698405` | artifact `11702445460`; digest `c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d` | preregistration ancestry checked before target outer score |
| KRAS retrospective | commit `322001e416b64695d36aa705cea633df935b96a3`, run `38141108831` | artifact `11702737754`; SHA-256 `722a1ad2dc20b22414c05addf3f91dadb8608827927a974fc6578f68d6582d41` | explicitly retrospective; 0 calibration/evaluation overlap; no V49 changes |
| Reference-module regression | run `38140133160`, job `114472131962` | workflow records | compact V49 reference implementation regression-locks frozen operators |

## Reporting note

The prospective cyclin/SCAPER result is the independent confirmation. KRAS is supportive retrospective evidence and must not be relabeled as untouched validation. Positive sequence-aware gain remains concentrated in JUN/bZIP; this limitation belongs in the abstract/discussion rather than being hidden.
