# V49 RA-SACT evidence table

This file separates validated development evidence, frozen mechanism ablations, independent confirmation, retrospective stress tests, qualification failures, and prior-art boundaries. The original protected final holdout remains sealed.

## Core evidence

| Evidence | Regime | Comparison | Result | Uncertainty / selection | Interpretation |
|---|---|---|---:|---|---|
| V49 R1 | JUN/bZIP | RA-SACT vs ACST | `0.6309003079` vs `0.6152611202` Spearman | delta `+0.0156391877`; 95% CI `[+0.0081278630,+0.0239528341]`; wins `34/52`; gate `6/6`; SACT selected `6/6` | sequence-aware transfer is useful in this regime |
| V49 R1 | MYO3 SH3 | RA-SACT vs SIMPLE_SELECTOR | both `0.7661099865` | gate ineligible `4/4`; exact prediction equality | gate removes the historical negative-transfer failure |
| Historical V37 | MYO3 SH3 | always-on SACT vs SIMPLE_SELECTOR | `0.7587466262` vs `0.7661099865` | delta `-0.0073633603`; 95% CI `[-0.0116776316,-0.0031207827]`; frozen reproduction exact | always-on sequence transfer is harmful here |
| Independent confirmation | Cyclin/SCAPER, target B3 | RA-SACT vs ACST vs SACT | `0.8579108844` vs `0.8579108844` vs `0.7843338153` | gate `rho=0.0737910`, one-sided `p=0.2881424`, ineligible; RA=ACST exactly; position-block RA 95% CI `[0.7009345,0.9147949]` | prospectively confirms fallback/protection on an unrelated non-sensitive motif-level system |
| Retrospective stress test | KRAS six-partner cohort | RA-SACT vs ACST vs always-SACT | `0.7301910344` vs `0.7301910344` vs `0.7319669789` | gate eligible `0/6`; exact ACST fallback `6/6`; always-SACT delta `+0.0017759445`, 95% CI `[-0.0114790499,+0.0134739205]` | third-family conservative-routing evidence; not pristine validation |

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

### SH3

| Arm | Macro Spearman | Difference vs experimental-only | 95% CI vs experimental-only |
|---|---:|---:|---|
| RA-SACT | `0.7661099865` | `0` | exact equality |
| Experimental-only SIMPLE_SELECTOR | `0.7661099865` | reference | — |
| Regime gate removed | `0.7648954116` | `-0.0012145749` | `[-0.0028424426,+0.0003205128]` |
| Calibration only | `0.7599612011` | `-0.0061487854` | `[-0.0100962593,-0.0022056343]` |
| Always-on SACT | `0.7587466262` | `-0.0073633603` | `[-0.0116776316,-0.0031207827]` |
| Consensus | `0.7576501350` | `-0.0084598516` | `[-0.0167260248,-0.0000926746]` |
| Sequence only | `0.7562879555` | `-0.0098220310` | `[-0.0182651189,-0.0011470985]` |

Successful frozen-ablation workflow: `38112886403`, head `763b054445b0ab2637a3a510a2aeadb9fe2642f3`, artifact `11691724459`, SHA-256 `6110eebb979dafb583b44858229d29ab12902eedf8aeb48edde4612c54fbfb17`. All ten reproduction/sealing checks passed; `posthoc_tuning=false`; `protected_holdout_opened=false`.

The verification repair at `a7025a5b0401677056015c3577dbb3599403ef8e` corrected an audit-helper transcription of the historical V37 calibration-weight operator. It did not change V49 predictions, folds, thresholds, candidate grids, budgets, or metrics.

## Reference-equivalence audit

The final SH3 reference-equivalence record is preserved at evidence-integration commit `15c062b67ed814e5d391546906e6316462195470`.

- status: `RA_SACT_SH3_REFERENCE_EQUIVALENCE_PASS`
- historical SH3 byte-equal targets: `8/8`
- workflow: `38139415543`
- artifact id: `11701488916`
- artifact SHA-256: `00ecb364143688ccac2224f143536e0493832b3d5bdf9fbeb943468784952d62`
- `architecture_changed=false`
- `posthoc_tuning=false`
- `protected_holdout_opened=false`

## Independent evidence closure

### Cyclin/SCAPER prospective confirmation

- target B3, ten source cyclins;
- `245` complete all-context substitutions;
- `12` source-only calibration variants;
- `233` evaluation variants over `13` positions;
- gate `rho=0.0737910139`, one-sided `p=0.2881423715`, ineligible;
- selected ACST `FULL_RIDGE(lambda=100)`;
- RA-SACT/ACST Spearman `0.8579108844`;
- SACT Spearman `0.7843338153`;
- conservative position-block RA 95% CI `[0.7009344892,0.9147948672]`;
- RA-SACT equals ACST exactly.

Workflow run `38139315394`, job `114469698405`, artifact `11702445460`, digest `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d` completed successfully.

This confirms the fallback/protection policy independently. It does not supply a second positive sequence-aware gain.

### KRAS retrospective stress test

The earlier pristine KRAS qualification correctly failed the frozen `>=3000` exact-shared-mutation criterion at `2797`; that threshold was not relaxed. A separate retrospective analysis later used the already-established V28 high-confidence KRAS cohort and is explicitly labeled retrospective rather than untouched validation.

- `352` common high-confidence mutation identities across six contexts;
- `19` calibration / `333` disjoint evaluation measurements per held-out partner;
- gate eligible `0/6`;
- sequence selected `0/6`;
- exact ACST fallback `6/6`;
- RA-SACT = ACST macro Spearman `0.7301910344`;
- always-on SACT `0.7319669789`;
- always-SACT minus ACST `+0.0017759445`, 95% CI `[-0.0114790499,+0.0134739205]`.

Workflow `38141108831`; artifact `11702737754`; artifact SHA-256 `722a1ad2dc20b22414c05addf3f91dadb8608827927a974fc6578f68d6582d41`.

KRAS strengthens the fallback/regime-dependence story but does not provide a reliable positive sequence-transfer effect and is not pristine independent validation.

### Qualification failures retained

- **BindingGYM:** outcome-blind geometry qualification failed before outcome inspection; no performance evidence was promoted.
- **ATGL:** qualification failed before target scoring because the released codon-resolution data did not provide the frozen author-defined single-amino-acid scalar; no aggregation rule was invented after access.
- **Stricter exact-construct cyclin follow-up:** terminated before protected B3 scoring because reproducible complete exact assay-construct sequences were unavailable; canonical sequences were forbidden by the stricter freeze.

## Frozen R1 integrity checklist

All ten frozen conditions passed in run `38077871933`: historical metrics, geometry, source/sequence integrity, sealed holdout, JUN eligibility/selection/gain/wins, SH3 ineligibility, and exact fallback.

## Evidence-strength conclusion

Supported now:

- integrity-verified, reproducible V49 R1;
- statistically supported positive sequence-aware evidence in JUN;
- demonstrated negative transfer and exact fallback in SH3;
- frozen mechanistic ablation with successful historical reproduction;
- prospectively frozen independent non-sensitive fallback/protection confirmation in cyclin/SCAPER;
- retrospective cross-family fallback/protection evidence in KRAS;
- negative/aborted qualification attempts preserved without criterion relaxation;
- protected original holdout remains sealed.

Remaining limitations concern generality and claim strength: the independent confirmation is motif-level and fallback-only, positive sequence-aware gain remains concentrated in JUN/bZIP, and worldwide novelty is not established by repository literature searches.
