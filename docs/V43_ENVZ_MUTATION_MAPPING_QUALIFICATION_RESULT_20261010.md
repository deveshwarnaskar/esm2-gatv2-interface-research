# V43 EnvZ mutation-mapping qualification — frozen result — 2026-10-10

**FINAL STATUS: `V43_ENVZ_MAPPING_FAIL_FULL_1140`. Architecture score: NONE. Novelty claim: NONE. Protected original project final holdout remained SEALED.**

## Frozen question

Could the anonymous integer indices in the PNAS 2023 EnvZ supplementary assays be mapped reproducibly to physical single-substitution identities, and do S07/S08/S09 share the full expected 1,140 canonical missense substitutions?

The protocol was frozen before reading the V43 qualification result. Row-order matching was forbidden; all assays had to be joined through the explicit integer `index` and the pinned author mapping.

## Pinned provenance

- Article DOI: `10.1073/pnas.2221163120`
- PMCID: `PMC10160972`
- Author repository: `d-ghose/laub`
- Pinned author-repository commit: `a78399cb50b44e9432c05757392d110845b579aa`
- Mapping file: `index_variant_pairs.csv`
- Mapping SHA-256: `c4a0a747068b54fbc49a5b238bd6e7358ce246ec71f376d85807ee88b7b508cc`
- Europe PMC supplementary ZIP SHA-256: `18c93f43d225e69f873c82cd835dd5ea51a8866dd2b87e5a030f9de9657b5170`

The pinned author mapping is headerless and contains explicit `(integer index, 60-aa variant sequence)` pairs.

## Mapping geometry

The mutation map itself passed exactly:

| class | count |
|---|---:|
| WT | 1 |
| canonical missense | 1,140 |
| stop | 60 |
| invalid | 0 |
| total | 1,201 |

The inferred 60-aa WT sequence is:

`LADDRTLLMAGVSHDLRTPLTRIRLATEMMSEQDGYLAESINKDIEECNAIIEQFIDYLR`

The WT mapping index is `9`.

There were no duplicate assay indices, no duplicate mapping indices, and no assay index absent from the pinned author map.

## Assay coverage

| assay | rows | present missense | missing missense | present stop | WT |
|---|---:|---:|---:|---:|---:|
| S07 / OmpR | 1,182 | 1,121 | **19** | 60 | 1 |
| S08 / RstA | 1,201 | 1,140 | 0 | 60 | 1 |
| S09 / CpxR | 1,201 | 1,140 | 0 | 60 | 1 |

Therefore the exact three-way shared canonical-missense cohort contains **1,121 mutations**, not 1,140.

The 19 real missense identities absent from S07 are:

`D44M`, `E39I`, `E39N`, `E53I`, `E53N`, `I56D`, `L25Y`, `N42F`, `N42M`, `N42Q`, `N49F`, `N49W`, `Q54D`, `Q54F`, `Q54I`, `R60Q`, `S40M`, `T6Q`, `Y36I`.

S07 is not missing stop or WT rows. Thus the 19-row deficit cannot be dismissed as controls/stops.

## Frozen decision

- exact 1/1140/60/0 mapping geometry: **PASS**
- no duplicate mapping/assay indices: **PASS**
- all assay indices resolvable through pinned map: **PASS**
- all 1,140 missense identities present in S08: **PASS**
- all 1,140 missense identities present in S09: **PASS**
- all 1,140 missense identities present in S07: **FAIL (1,121/1,140)**
- full 1,140 three-way shared missense panel: **FAIL**
- protected original final holdout sealed: **PASS**

Therefore V43 is a formal full-panel qualification **FAIL**. This checkpoint must not be rewritten as a pass by silently dropping the 19 missing S07 mutations.

## What V43 does establish

V43 resolves the earlier provenance ambiguity completely: the supplementary integer indices can be mapped reproducibly to physical EnvZ single substitutions using the pinned author repository. It also identifies a large, exact, provenance-clean **1,121-missense cohort shared by OmpR, RstA, and CpxR**.

That 1,121 cohort may be scientifically useful, but using it for prediction requires a **new separately frozen checkpoint** with its own access regime, target variable, calibration rule, evaluation metric, baselines, and pass/fail criteria before any architecture scores are read.

Raw result: `results/v43_envz_mapping_qualification_20261010/qualification.json`.

GitHub Actions independently ran the focused mapping tests, downloaded the pinned author map and Europe PMC supplements, executed the frozen qualification, and committed the raw result successfully.
