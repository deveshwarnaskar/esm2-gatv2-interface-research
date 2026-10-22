# V55 full follow-up: source transfer and publication-disjoint sensitivity (2026-10-23)

**Outcome:** descriptive source-only transfer feasibility **positive but not independently established**; V49/ESM-2/GATv2 model performance **not measured** in V55. No publication or novelty promotion.

**Frozen predecessor:** `6525de8`, before evaluating source-transfer mutation-response effects.

## Provenance and software

Official SKEMPI 2.0 `skempi_v2.csv` SHA256 `76f8e60d09eaa4f05fb265063886859a86895c0b2fb225e31fe82928a883972d`. Official cleaned structures archive SHA256 `82418131a3864aa8484ea6ec300e58f9bc0349e21530f83f7ce336b41589a95a`. Both remain local on D: in `data/external_skempi2/`, ignored by Git.

Completed executables:
- `scripts/v55_source_only_transfer_feasibility.py` -> `results/v55_source_only_transfer_feasibility.json`
- `scripts/v55_audit_partner_independence.py` -> `results/v55_partner_independence_audit.json`
- `scripts/v55_reference_disjoint_sensitivity.py` -> `results/v55_reference_disjoint_sensitivity.json`

The scripts use source-only measurements of an **identical aligned mutation** from other protein-interaction partner contexts to predict the held-out partner's affinity-change response. This is **not frozen V49 RA-SACT**, not a trained neural predictor, and not generation of a new protein.

## Frozen source-only control (before publication-reference exclusion)

Five screened protein-name groups. Following numeric temperature, wild-type residue and source/target reference correspondence, two groups remained, giving **7 held-out partner contexts**.

| Metric | Initial source-only baseline |
|---|---:|
| Held-out partner contexts with >=4 source-overlap variants | 7 |
| Macro Spearman across contexts | 0.6555797847 |
| Macro MAE (source-median transfer) | 0.9085962157 |
| Macro MAE (zero mutation-effect prediction) | 1.5478243094 |
| Macro MAE (source-global-mean prediction) | 1.2993466676 |

This is a retrospective descriptive signal that same-mutation effects across related contexts may correlate.

## Independence check and *post-hoc* publication-disjoint sensitivity

Six of seven held-out contexts shared at least one publication/reference ID with their source contexts, although the audit did not find exact duplication of full variant/affinity/temperature tuples. Shared publications diminish independence.

A more conservative **post-hoc sensitivity**, excluding individual source measurements from any reference ID present in the held-out context, gave:

| Metric | Reference-disjoint sensitivity |
|---|---:|
| Contexts with >=4 evaluable aligned mutations | **3 of 7** |
| Macro Spearman across those three contexts | **0.4153749156** |
| Macro source-median MAE | **0.8931200860** |
| Macro zero-effect MAE | **1.2142504521** |
| Macro source-global-mean MAE | **0.9119311358** |

The large 4-context candidate family with ~190-191 source-matched mutations per context had **zero surviving matched mutations** after excluding shared publications; all four contexts dropped out of the stricter Spearman/MAE summary. The remaining 3 contexts are from the smaller family, with only 5–8 shared mutations each.

Among those same 3 contexts, initial Spearman results before exclusion were about **0.826 / 0.500 / 0.455**; after exclusion about **0.491 / 0.300 / 0.455**. Thus **0.656 vs 0.415 is not a valid matched-set performance comparison**, since four contexts vanish entirely after filtering. Source-median and source-global-mean baseline MAEs differ by just ~0.0192 in the stricter three-context comparison, a tiny exploratory margin.

## Decision

**NO VALIDATED INDEPENDENT MODEL IMPROVEMENT.** The SKEMPI source-only feasibility result is interesting but has insufficient independent coverage, publication overlap, and no new neural architecture evaluation. It cannot be turned into an ESM-2/GATv2/V49 success claim. No hidden original test/holdout was accessed.

The earlier 222 train / 62 dev ESM-2/GATv2 analysis had NLL improvements with intervals including zero and lower top-1 recovery; existing V49+graph response studies did not beat frozen V49 overall. The original Stage C was negative. Preserve them all.

## Scientific next gate

A new dataset/protocol must establish publication/source- and protein-family-independent measured mutation-response outcomes, verify residue/assay construct alignment, and provide enough **overlapping** mutations per context. Strong controls: frozen V49, same-mutation transfer, simple calibrated ESM-2, geometry-only GATv2, internal V49-conditioned graph, and matched late fusion. Avoid new unblinded variants of reused JUN or SKEMPI outcomes and do not unseal original holdout for selection.

The source-only experiment **does not** validate no-measurement de novo design. For de novo prediction, the V49 measurement-panel absence remains fundamental.

## Reproduction

```bash
cd /mnt/d/V55_Independent_Data_Gate_20261023
export PYTHONPATH=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/lib/python3.12/site-packages
P=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv/bin/python
"$P" scripts/v55_source_only_transfer_feasibility.py --csv data/external_skempi2/skempi_v2.csv --pdb-dir data/external_skempi2/PDBs --screen results/v55_structural_sibling_screen.json --out results/v55_source_only_transfer_feasibility.json
python3 scripts/v55_audit_partner_independence.py --csv data/external_skempi2/skempi_v2.csv --result results/v55_source_only_transfer_feasibility.json --out results/v55_partner_independence_audit.json
"$P" scripts/v55_reference_disjoint_sensitivity.py --csv data/external_skempi2/skempi_v2.csv --pdb-dir data/external_skempi2/PDBs --screen results/v55_structural_sibling_screen.json --out results/v55_reference_disjoint_sensitivity.json
```

Note: the reference-disjoint sensitivity was added **after the first outcome was seen**. Do not claim it was a preregistered confirmatory outcome, and do not tune later models on these same exposed targets.

