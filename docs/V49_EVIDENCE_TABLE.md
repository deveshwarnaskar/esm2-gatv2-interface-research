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

## Independent evidence closure

- **BindingGYM:** outcome-blind geometry qualification failed before outcome inspection; no performance evidence.
- **KRAS:** frozen `>=3000` exact shared-mutation criterion failed at `2797`; no outer score; threshold not relaxed; prior KRAS project use was later found.
- **Cyclin/SCAPER:** prospectively frozen non-sensitive confirmation passed and completed.

Cyclin/SCAPER details:

- target `B3`, ten source cyclins;
- `245` complete all-context substitutions;
- `12` source-only calibration variants;
- `233` evaluation variants over `13` positions;
- gate `rho=0.0737910139`, one-sided `p=0.2881423715`, ineligible;
- selected ACST `FULL_RIDGE(lambda=100)`;
- RA-SACT/ACST Spearman `0.8579108844`;
- SACT Spearman `0.7843338153`;
- mutation-level RA 95% CI `[0.8106223359,0.8921165536]`;
- conservative position-block RA 95% CI `[0.7009344892,0.9147948672]`;
- RA-SACT equals ACST exactly.

Workflow run `38139315394`, job `114469698405`, artifact `11702445460`, digest `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d` completed successfully.

This confirms the fallback/protection policy independently. It does not supply a second positive sequence-aware gain.

## Frozen R1 integrity checklist

All ten frozen conditions passed in run `38077871933`: historical metrics, geometry, source/sequence integrity, sealed holdout, JUN eligibility/selection/gain/wins, SH3 ineligibility, and exact fallback.

The historical V37 repair was verification-only and did not alter any V49 scientific choice or prediction.

## Evidence-strength conclusion

Supported now:

- integrity-verified, reproducible V49 R1;
- significant positive sequence-aware evidence in JUN;
- demonstrated negative transfer and exact fallback in SH3;
- frozen mechanistic ablation;
- prospectively frozen independent non-sensitive fallback/protection confirmation in cyclin/SCAPER;
- protected original holdout remains sealed.

Remaining limitations concern generality and claim strength: the independent confirmation is motif-level and fallback-only, and there is not yet a second independent full-protein family where the sequence-aware branch activates and improves over ACST.
