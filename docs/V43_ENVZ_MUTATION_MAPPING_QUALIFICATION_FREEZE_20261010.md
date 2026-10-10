# V43 EnvZ mutation-mapping qualification — frozen protocol — 2026-10-10

**Scope: dataset qualification only. No architecture score is permitted on V43. The protected original project final holdout remains SEALED.**

## Question

Can the anonymous integer `index` values in the PNAS 2023 EnvZ supplementary assay tables be mapped reproducibly to physical single-substitution identities, and do Dataset S07, S08, and S09 share the full expected 1,140 canonical missense substitutions?

V40 established that S07/S08/S09 contain 1,182 / 1,201 / 1,201 unique assay rows respectively, but it deliberately did not infer mutation identities from row order. V43 resolves that provenance gap before any predictive protocol is considered.

## Frozen public sources

- Article: *Marginal specificity in protein interactions constrains evolution of a paralogous family*.
- PMCID: `PMC10160972`.
- DOI: `10.1073/pnas.2221163120`.
- Europe PMC supplementary archive: `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10160972/supplementaryFiles`.
- Author analysis repository: `d-ghose/laub`.
- Pinned author-repository commit: `a78399cb50b44e9432c05757392d110845b579aa`.
- Mutation-index map: `index_variant_pairs.csv` at that exact commit.

All downloaded bytes and selected CSVs must be SHA-256 recorded in the V43 result.

## Frozen mapping algorithm

1. Read the pinned `index_variant_pairs.csv` as integer `index` -> variant sequence.
2. Require unique integer indices and a common sequence length.
3. Infer the wild-type sequence independently of row order by taking the modal canonical amino acid at each sequence position across the complete mapping library. Stop `*` is ignored for the modal residue.
4. Classify each indexed sequence relative to this inferred WT:
   - zero differences: `WT`;
   - exactly one difference to one of the 20 canonical amino acids: `MISSENSE`;
   - exactly one difference to `*`: `STOP`;
   - anything else: `INVALID`.
5. The mapping passes its geometry check only if it contains exactly:
   - 1 WT row;
   - 1,140 missense rows = 60 positions x 19 non-WT amino acids;
   - 60 stop rows = 60 positions x one stop;
   - 0 invalid rows;
   - 1,201 total unique indices.
6. For each of S07/S08/S09, parse the explicit integer `index` column. Never align by row number.
7. Every assay index must occur in the pinned author map.
8. Compute the per-assay missense index sets and their three-way intersection.

Missense mutation keys are reported in 1-based **60-aa domain-local numbering only** (`WT residue + local position + mutant residue`). V43 does not invent absolute EnvZ residue numbering.

## Frozen decision rule

`V43_ENVZ_MAPPING_PASS_FULL_1140` requires all of the following:

- exact 1/1140/60/0 WT/missense/stop/invalid mapping geometry;
- no duplicate mapping indices;
- no duplicate assay indices;
- no assay index absent from the pinned map;
- all **1,140 missense identities present in all three S07/S08/S09 assay tables**.

If any real missense identity is absent from any assay, V43 is **not** a full-panel pass. The result must instead record the exact missing mutation identities and the size of the common cohort; a reduced-cohort prediction protocol, if scientifically justified later, must be frozen as a new checkpoint before any model scores are read.

Missing stop/control rows do not invalidate the full-missense qualification.

## Integrity / anti-leakage rules

- No model fitting or architecture scoring on V43.
- No target-specific performance metric may influence the mapping decision.
- No row-order matching is allowed.
- No mutation may be silently dropped to make the expected count fit.
- The original protected project final holdout remains sealed.

## Promotion consequence

A full pass only qualifies EnvZ/OmpR-RstA-CpxR as a candidate independent assay family for a later preregistered experiment. It does **not** itself establish ACST/SACT performance, generalization, or novelty.
