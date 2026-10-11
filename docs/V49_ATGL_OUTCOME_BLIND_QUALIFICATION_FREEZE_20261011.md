# V49 RA-SACT — ATGL outcome-blind independent-family qualification freeze — 2026-10-11

**STATUS: FROZEN BEFORE DOWNLOADING OR INSPECTING THE RELEASED ATGL OUTCOME WORKBOOK. Protected original final holdout remains SEALED.**

## Candidate

Kohlmayr et al., *Mutational scanning pinpoints distinct binding sites of key ATGL regulators in lipolysis*, Nature Communications 15, 2516 (2024), DOI `10.1038/s41467-024-46937-x`.

The publication reports deep mutational interaction perturbation profiles for the same mutable human ATGL/PNPLA2 protein against five regulatory interaction partners:

- `CGI-58`
- `G0S2`
- `PLIN1`
- `PLIN5`
- `CIDEC`

A repository-wide search performed before this freeze returned no ATGL/PNPLA2/CGI-58/G0S2/PLIN1/PLIN5/CIDEC result, so this candidate is not known to have been used previously in the project.

## Qualification is outcome-blind

The qualification step may inspect only:

- workbook/file identity and SHA-256;
- sheet names, column names and data types;
- variant identifiers;
- partner/context identifiers;
- counts of rows and non-missing numeric cells;
- exact-equality/duplicate structure without reading score magnitudes;
- public protein/partner sequence metadata required to define V49 sequence distance.

It must not use score magnitudes, correlations, rankings, V49 predictions, or target outcomes to choose the cohort, target, calibration budget, thresholds, representations or source contexts.

## Frozen compatibility rules

The candidate qualifies only if all of the following hold without relaxing any criterion after workbook access:

1. One common mutable ATGL reference is used across at least three distinct interaction-partner contexts.
2. All five prespecified contexts above are present in the released data. If a context is absent, qualification fails; do not silently drop it.
3. A stable single-amino-acid variant identifier can be recovered for each scored ATGL variant.
4. At least **200 distinct ATGL variant identities** have finite numeric interaction scores in **all five contexts** after using only the authors' released final/combined interaction profiles. No score-value threshold may be introduced by this audit.
5. Exact duplicate variant/context records, if any, must be resolvable by an author-defined replicate/combined-score field. If resolving duplicates would require choosing among values based on their magnitude, qualification fails.
6. The five context profiles must not be exact copies of one another on the common matrix.
7. The source object must be pinned by SHA-256 before any V49 scoring.
8. Partner sequence representations must be recoverable from public curated sequence records corresponding to the assay species/construct identity without using ATGL interaction outcomes.

If any rule fails, record `ATGL_QUALIFICATION_FAIL` and stop. Do not search within the workbook for a more favorable subset.

## Frozen target selection

If the dataset qualifies, choose exactly one protected target context by lexicographically ascending SHA-256 of the UTF-8 canonical partner identifier from the fixed list above.

The hashes were computed from identifiers only before workbook access. The resulting target is:

**`PLIN1`**

The remaining four contexts become source contexts: `CGI-58`, `G0S2`, `PLIN5`, `CIDEC`.

This target choice is independent of all outcome values.

## Frozen access geometry

If qualification passes:

- use the complete-case variant identities shared by all five contexts, sorted deterministically by the recovered canonical variant identifier;
- use exactly **19 target calibration variants**;
- select those 19 variants using the existing source-only high-variance rule on the four source landscapes only;
- all remaining common variants form the disjoint target evaluation set;
- calibration/evaluation overlap must be zero;
- no target evaluation outcome may enter gate computation, calibration selection, candidate selection, threshold selection or representation choice.

## Frozen V49 policy

Apply V49 RA-SACT unchanged:

- normalized unit-cost Levenshtein partner-sequence distance;
- source-only landscape distance `1 - Spearman`;
- one-sided Mantel reliability gate;
- 5,000 permutations;
- eligibility iff `rho > 0` and `p_one_sided < 0.05`;
- deterministic seed `20261010` for this one-shot target confirmation;
- matched ACST candidate family unchanged;
- SACT grid `tau in {0.1,1,10,100}`, `beta in {0,0.5,1,2,4,8,16}` unchanged;
- exact ACST fallback when gate-ineligible;
- if eligible, SACT must beat ACST strictly under source-only inner evaluation; ties return ACST.

## Interpretation rule

This candidate is intended to provide a pristine, non-sensitive independent-family confirmation because it was not found in project history before the freeze.

No numerical PASS threshold is invented beyond V49's frozen internal policy. The one-shot result—positive, neutral or negative—must be preserved. Publication readiness is reassessed only after the frozen run is complete; an unfavorable result is not permission to change V49 or create V50.
