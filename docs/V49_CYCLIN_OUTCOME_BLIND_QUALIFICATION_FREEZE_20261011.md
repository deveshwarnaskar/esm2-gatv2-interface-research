# V49 RA-SACT — cyclin docking outcome-blind independent-context qualification freeze — 2026-10-11

**STATUS: FROZEN BEFORE DOWNLOADING OR INSPECTING THE MUTATIONAL-SCAN SCORE WORKBOOKS. Protected original final holdout remains SEALED.**

## Candidate

Örd et al., *High-throughput investigation of cyclin docking interactions reveals the complexity of motif binding determinants*, Nature Communications 16 (2025), DOI `10.1038/s41467-025-62765-z`.

The study screened mutational libraries of fixed 13-mer docking peptides against 11 human cyclin contexts:

`D1`, `D2`, `D3`, `E1`, `E2`, `A1`, `A2`, `B1`, `B2`, `B3`, `F`.

A repository-wide search before this freeze returned no result for this SIMBA/cyclin dataset, so it is not known to have been used previously in the project.

This is a deliberately secondary validation regime: the mutable object is a protein-derived short linear peptide motif rather than a folded full-length protein. It can test the transfer policy across protein partners but cannot by itself establish generality to full folded proteins.

## Outcome-blind qualification

Before score access, the qualification step may inspect only:

- supplementary object identity and SHA-256;
- sheet/column names and data types;
- peptide/library identifiers and wild-type peptide sequences;
- mutation identifiers;
- cyclin/context identifiers;
- counts of variants and non-missing cells;
- library-design labels such as saturation-mutagenesis versus alanine-scan;
- exact assay-construct sequence metadata.

It must not use functional-score magnitudes, rank correlations, V49 predictions, or target outcomes to select the peptide, target, calibration panel, representation, thresholds, or source contexts.

## Frozen peptide-selection rule

Among author-designated **saturation-mutagenized** fixed peptide parents only:

1. require one canonical 13-mer wild-type peptide parent;
2. require at least **100 distinct single-amino-acid variant identities** with finite author-computed SIMBA scores in all 11 cyclin contexts;
3. require the 11 context profiles not to be exact copies;
4. require a stable author-defined variant identifier without audit-defined replicate aggregation;
5. require exact assay-construct sequences for all 11 cyclins to be recoverable from released metadata or an author-linked sequence source.

If multiple peptide parents qualify using metadata/non-missingness only, choose exactly one by lexicographically ascending SHA-256 of its canonical peptide identifier (protein/source identifier plus wild-type 13-mer sequence, UTF-8). Score magnitudes must not enter this choice.

If none qualify, record `CYCLIN_QUALIFICATION_FAIL` and stop. Do not lower the 100-variant threshold or merge peptide parents after workbook inspection.

## Frozen target context

Target choice is made from the fixed context identifiers before workbook access. SHA-256 ordering of `D1,D2,D3,E1,E2,A1,A2,B1,B2,B3,F` selects:

**target = `B3`**

The other ten cyclins are source contexts.

## Frozen access geometry

If qualification passes:

- use the complete-case single-amino-acid variants for the selected fixed peptide parent, sorted by canonical variant identifier;
- use exactly **19 target calibration variants**, selected from source landscapes only by the existing high-variance rule;
- all remaining variants form the disjoint target evaluation set;
- calibration/evaluation overlap must be zero;
- target evaluation scores are forbidden from all gate, representation, model-selection and threshold decisions.

## Frozen V49 policy

Apply RA-SACT unchanged:

- partner/context distance: normalized unit-cost Levenshtein distance over the exact assay cyclin constructs;
- source landscape distance: `1 - Spearman`;
- one-sided Mantel gate, 5,000 permutations, alpha `0.05`;
- one-shot deterministic seed `20261010`;
- matched ACST candidate family unchanged;
- SACT grid `tau in {0.1,1,10,100}`, `beta in {0,0.5,1,2,4,8,16}` unchanged;
- gate-ineligible means exact ACST fallback;
- if eligible, SACT must strictly beat ACST by source-only inner evaluation; ties return ACST.

No new score threshold defines success. Positive, neutral, or negative results must be preserved. No V49/V50 change is authorized by an unfavorable result.

## Interpretation boundary

A successful outcome-blind run would be pristine evidence for the *transfer policy across interaction contexts* in a protein-derived peptide landscape, but because the mutable object is a short linear motif, it is complementary rather than a perfect substitute for an untouched full-protein validation family.
