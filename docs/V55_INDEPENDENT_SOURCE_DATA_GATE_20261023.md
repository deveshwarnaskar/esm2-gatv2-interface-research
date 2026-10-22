# V55 source-only independent-data eligibility gate (2026-10-23)

**Status: eligibility and structure-alignment audit COMPLETED; NOT a trained protein-design result.**
**Branch:** `research/v55-independent-data-gate-20261023`.

## Why this experiment

Earlier V52/V54 software tests and geometry-only training cannot establish V49 response benefit. Separately inspected concurrent branches already include **27 trained V49+ESM-2/GATv2 response fits** (`research/v49-contact-response-model-20261022`), a larger ESM-2/GATv2 study with **222 source training/62 development complexes** (`research/oriented-gatv2-trained-audit-20261022`), and a three-structured-partner source-trained JUN transfer study (`research/jun-3struct-source-trained-internal-20261022`). All report a negative/no-promotion decision. Re-running these or cherry-picking a promising seed is not a valid independent success.

## New public resource

SKEMPI 2.0 (Jankauskaite et al. 2019), a published compilation of measured protein-protein interaction mutation effects linked to PDB complexes.

- Official table: https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv
- Official cleaned PDBs: https://life.bsc.es/pid/skempi2/database/download/SKEMPI2_PDBs.tgz
- Table SHA256: `76f8e60d09eaa4f05fb265063886859a86895c0b2fb225e31fe82928a883972d`
- Structure archive SHA256: `82418131a3864aa8484ea6ec300e58f9bc0349e21530f83f7ce336b41589a95a`
- Data stored on D: under `data/external_skempi2/`, excluded from Git. Only scripts, small audit reports, and source URLs/hashes enter Git. No large new dependencies or downloads on C:.

## Eligibility checkpoints

| Screening stage | Eligible |
|---|---:|
| Official raw records | 7,085 |
| Exact positive numerical wild-type and mutant affinities | 6,611 |
| Aligned single mutations with complete N/CA/C on modified residue | **4,829** |
| Distinct structural interaction keys represented | **316** |
| Interaction keys with >=12 such records | **85** |
| Provisional same-mutated-protein-name families with >=3 distinct partner names, each >=12 records | **5** |
| Among those, families where every cross-partner mutated-chain pair has >=20 aligned positions, >=80% identity, >=60% shorter-chain coverage | **5** |

All **345** unique corresponding cleaned PDB files were locally available and parsed. All 5,112 single-mutation records with cleaned notation matched the expected wild-type amino acid and complete N/CA/C backbone before filtering affinity data. These are *necessary* consistency checks, not proof of reference construct validity or family independence.

The five provisional families have 817, 94, 79, 72 and 45 filtered measurements, respectively. Cross-context aligned mutated-site overlap (in three or more contexts) is 11, 0, 25, 24 and 5 sites, respectively. In particular **one nominal family has zero sites shared across all three contexts**, so high sequence identity alone does not guarantee a usable matched mutation landscape.

## Important limits

- SKEMPI's PDB names and protein names are not a leakage-safe homology split; explicit sequence clustering and connected components are still needed.
- Structural maps and residue identity checks do not prove the actual construct was the same as the published structure or that experimental methods, temperatures and assay conditions are directly comparable.
- Same mutation recorded repeatedly in different publications is not an independent replicate; methodology and duplicate handling must be frozen before supervised training.
- No fit, tuning or performance claim has been made on SKEMPI. **None of the original final holdout, original PINDER test, or legacy PINDER validation was accessed.**
- V49 needs source partner mutation landscapes and often calibrated target measurements. This data-gate cannot remove that intrinsic de novo limitation.
- Prior art includes SPURS (Nature Communications, 2025), LM-Design (ICML 2023), and existing protein-interface mutation-effect prediction papers. There is no demonstrated exact-mechanism novelty yet.

## Next locked evaluation (before viewing mutation-effect outcomes)

**Read-only response-transfer feasibility control:** for all five provisional families (not handpicked after results), align mutations to one reference mutated-chain sequence; consolidate identical mutation identities only within source partner contexts; compute measured affinity-ratio effects from exact positive values and reported temperatures; for each partner as leave-one-partner-out target, use only exact same-mutation measurements from *other* partner contexts. Evaluate uncalibrated source-only median response vs held-out target effect and a zero-change baseline, restricting to variants truly supported in source; report full per-family coverage and failures. Do not fit an ESM-2/GATv2 adapter from outcomes before finalizing a proper nonoverlapping training/development/final protocol. If insufficient shared variants or inconsistent source effects, stop that proposed V49 transfer route instead of manufacturing positives.

Even a positive observed sibling correlation in a historical public dataset would be **mechanism feasibility**, not independent de novo design performance or journal publication evidence.

## Reproduce the eligibility audits

```bash
cd /mnt/d/V55_Independent_Data_Gate_20261023
python3 scripts/v55_audit_skempi_eligibility.py --csv data/external_skempi2/skempi_v2.csv --out results/v55_skempi_eligibility_audit.json
python3 scripts/v55_align_skempi_backbones.py --csv data/external_skempi2/skempi_v2.csv --pdb-dir data/external_skempi2/PDBs --out results/v55_skempi_backbone_audit.json
python3 scripts/v55_sibling_context_inventory.py --csv data/external_skempi2/skempi_v2.csv --out results/v55_skempi_sibling_contexts.json
# Requires Bio.Align from the existing cached Biopython environment:
PYTHONPATH=/mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv_metalic/lib/python3.12/site-packages /mnt/d/RA_SACT_ExternalBenchmark_20261021/.venv/bin/python scripts/v55_screen_structural_siblings.py --csv data/external_skempi2/skempi_v2.csv --pdb-dir data/external_skempi2/PDBs --out results/v55_structural_sibling_screen.json
```

