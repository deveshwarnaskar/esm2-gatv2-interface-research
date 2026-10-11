# V49 RA-SACT manuscript tables

All numerical values below are frozen aggregate results already preserved elsewhere in the repository. These tables are presentation-only and do not perform new analysis.

## Table 1. Dataset and access geometry

| System | Mutable object | Contexts | Calibration | Evaluation | Partner representation | Source-only gate | Paper role |
|---|---|---:|---:|---:|---|---|---|
| JUN / bZIP | full-protein mutation landscape | 52 partner contexts | 12 mutations per held-out target | 282 mutations per target | frozen partner sequences | eligible `6/6` folds | positive sequence-aware development regime |
| MYO3 SH3 | full-protein mutation landscape | 8 partner contexts | 19 AA measurements at frozen anchor site | 52 disjoint evaluation sites | frozen SH3 partner sequences | ineligible `4/4` folds | development negative-transfer / fallback regime |
| Cyclin / SCAPER | 13-residue docking motif | 11 cyclin contexts | 12 substitutions | 233 substitutions across 13 positions | canonical reviewed full-length human cyclin sequences, frozen outcome-blind | ineligible (`rho=0.0737910139`, `p=0.2881423715`) | preregistered independent motif-level fallback confirmation |

## Table 2. Primary quantitative results

| System / arm | Spearman | Matched reference | Delta | 95% interval / relevant uncertainty | Interpretation |
|---|---:|---|---:|---|---|
| JUN RA-SACT | `0.6309003079` | ACST `0.6152611202` | `+0.0156391877` | paired delta `[0.0081278630,0.0239528341]` | significant positive sequence-aware regime; wins `34/52` |
| JUN sequence-only | `0.6285874740` | ACST `0.6152611202` | `+0.0133263538` | paired delta `[0.0046957825,0.0222247603]` | sequence channel accounts for most JUN gain |
| SH3 RA-SACT | `0.7661099865` | SIMPLE_SELECTOR `0.7661099865` | `0` | exact prediction equality | source-only gate rejects sequence transfer `4/4` |
| SH3 always-on SACT | `0.7587466262` | SIMPLE_SELECTOR `0.7661099865` | `-0.0073633603` | paired delta `[-0.0116776316,-0.0031207827]` | significant negative transfer |
| SH3 sequence-only | `0.7562879555` | SIMPLE_SELECTOR `0.7661099865` | `-0.0098220310` | paired delta `[-0.0182651189,-0.0011470985]` | significant negative transfer |
| Cyclin/SCAPER RA-SACT | `0.8579108844` | ACST `0.8579108844` | `0` | position-block RA interval `[0.7009344892,0.9147948672]` | independent exact fallback confirmation |
| Cyclin/SCAPER SACT | `0.7843338153` | ACST `0.8579108844` | `-0.0735770692` | not used for tuning | rejected sequence-aware expert performs materially worse |

## Table 3. Closest prior-art boundary

| Prior-work family | Sparse target labels | Multi-task / multi-assay | Fixed mutable object with sibling contexts | Unseen context completion | Source-only sequence/landscape reliability test | Exact experimental-only fallback | RA-SACT collision assessment |
|---|---|---|---|---|---|---|---|
| ProteinNPT | yes | yes | not the defining setup | neighboring | not identified as the V49 rule | no exact V49 fallback identified | strong neighboring method; broad label-scarce/non-parametric novelty invalid |
| METALIC | yes | meta-learned tasks | no | yes, support/query task adaptation | no exact V49 rule identified | no exact V49 fallback identified | very close problem-class neighbor; broad few-shot adaptation novelty invalid |
| PRIMO | yes | cross-assay | no | yes | no exact V49 rule identified | no exact V49 fallback identified | important unseen-assay few-shot neighbor |
| FSFP | yes | meta-transfer | no | target-task adaptation | no exact V49 rule identified | no exact V49 fallback identified | minimal-wet-lab adaptation established |
| Multi-source DMS transfer | target-dependent | yes | generally diverse proteins/tasks | transfer to new proteins/tasks | no exact V49 rule identified | no exact V49 fallback identified | multi-source DMS transfer established |
| SynFit | yes | yes, multi-objective | can use same-protein multiple assays | not the exact held-out-partner protocol identified | no exact V49 rule identified | no exact V49 fallback identified | strong same-protein/multi-assay neighbor |
| Collaborative-filtering mutation models | sparse observations | yes in matrix sense | not the V49 interaction-context protocol | partial matrix completion | no | no | collaborative filtering is established prior art |
| Generic source-selection / mixture-of-experts | task-dependent | yes | generic | generic | reliability/source selection is established | generic fallback concepts established | gating and negative-transfer avoidance are not individually novel |

**Claim discipline:** `not identified` means no exact mechanism was found in the reviewed method; it does **not** certify that the feature is globally absent from all literature.

## Supplementary Table S1. Reproducibility and provenance

| Evidence object | Frozen reference | Verification |
|---|---|---|
| V49 development protocol | commit `341b9186d125e9fcb687cc2635dd97c13ff77fe4` | frozen before final R1 scoring |
| V49 canonical result | commit `72283a8b2c043b66a832a0e34b78028eb7308e02` | all ten R1 checks PASS |
| V49 integrity execution | run `38077871933` | success; artifact ID `11679098782` |
| Frozen mechanism ablation | run `38112886403` | success; no post-hoc tuning; protected holdout sealed |
| Cyclin preregistration | commit `8a29a2a2ae8802985e7499faa6e92acf0f8a43e0` | committed before outcome workbook access |
| Cyclin independent execution | run `38139315394`, job `114469698405` | success; artifact ID `11702445460`; digest `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d` |
| Reference-module regression | run `38140133160`, job `114472131962` | success; standalone module matches archived frozen operators |
| Original protected final holdout | `protected_holdout_opened=false` | remained sealed throughout development, ablation, and independent confirmation |

## Supplementary Table S2. Negative / aborted checkpoints retained

| Checkpoint | Outcome | Scientific role |
|---|---|---|
| Old Gate C ESM-2 + GATv2 line | no reliable family-general improvement under frozen gate | prevents claiming legacy neural architecture success |
| MYO3 SH3 always-on SACT | significantly below experimental-only fallback | establishes sequence negative transfer |
| ESM-2-anchored SH3 transfer | no robust upgrade over simple calibrated selector | PLM similarity not universally sufficient |
| BindingGYM independent search | failed outcome-blind geometry qualification before outcome access | preserves qualification integrity; no performance claim |
| KRAS independent cycle | frozen `>=3000` shared-substitution requirement failed at `2797`; no outer score | threshold was not relaxed after failure |
| Cyclin/SCAPER | qualification passed; source-only gate rejected SACT; exact ACST fallback succeeded | independent prospective protection evidence |
