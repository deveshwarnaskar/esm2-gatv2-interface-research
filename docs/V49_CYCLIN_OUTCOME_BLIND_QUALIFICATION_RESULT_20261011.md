# V49 RA-SACT — cyclin docking outcome-blind qualification result — 2026-10-11

**STATUS: `CYCLIN_QUALIFICATION_FAIL_EXACT_ASSAY_CONSTRUCT_SEQUENCES_UNAVAILABLE`. V49 target scoring was NOT run.**

The qualification contract was frozen in `docs/V49_CYCLIN_OUTCOME_BLIND_QUALIFICATION_FREEZE_20261011.md` before mutational-scan score access.

## What passed

The processed mutational-scan object is suitable at the landscape level:

- Supplementary Data 4 SHA-256: `ba82948a298f2980cac41cc1c051dc9113938e2383a2d768dbcf810bf450a6da`.
- It contains author-computed SIMBA scores for 11 contexts: D1, D2, D3, E1, E2, A1, A2, B1, B2, B3 and F.
- The author design category `DMS` maps to the saturation-mutagenesis libraries described in the Methods.
- Outcome-blind parent qualification identified 26 fixed 13-mer parent groups satisfying the frozen `>=100` complete single-amino-acid variant criterion.
- The pre-frozen SHA-256 parent-selection rule selected the TP53 parent.
- The selected parent has **245** complete single-amino-acid variants across all 11 contexts.
- The protected target fixed from context identifiers alone is **B3**; the other ten contexts would have been sources.
- No score magnitude was used to select the parent, target, calibration budget, threshold or representation.

## Why the frozen qualification fails

The frozen contract also requires the **exact assay cyclin construct sequences** for all 11 contexts before the V49 sequence-distance channel can be computed.

The publication Methods state that the human cyclin constructs are not generic canonical full-length sequences: intrinsically disordered N- and/or C-termini were truncated, and a triple alanine mutation was introduced in the conserved CDK-binding interface of each cyclin (at positions corresponding to cyclin A2 K266, E295 and F304), except cyclin F.

Therefore substituting canonical UniProt sequences would materially change the sequence-distance representation and violate the frozen protocol.

The authors' Mendeley Data version 3 describes a `Supplementary Table 6. Plasmids used in the study`, but the anonymous public Mendeley file API returned HTTP `401` in GitHub Actions run `38142435333`. The final Nature Supplementary Data numbering no longer exposes that plasmid table as an openly downloadable spreadsheet; the published Supplementary Data 6 is instead the combined binding-motif dataset. A final public-source search recovered the construct-design description but not a complete, unambiguous set of the exact 11 assay construct sequences/ranges.

Because exact constructs were a prospectively frozen qualification requirement, the audit does **not** replace them with canonical sequences, infer truncation boundaries, or introduce a post-freeze representation rule.

## Decision

`CYCLIN_QUALIFICATION_FAIL_EXACT_ASSAY_CONSTRUCT_SEQUENCES_UNAVAILABLE`

- landscape/variant criterion: **PASS** (`245` complete variants for the deterministically selected parent)
- exact partner-construct representation criterion: **FAIL**
- V49 B3 target scoring: **NOT RUN**
- target outcomes used for model selection: **NO**
- qualification rule relaxed after inspection: **NO**
- protected original final holdout opened: **NO**
- V49/V50 architecture changed: **NO**

This candidate remains potentially valuable if the exact assay construct sequences are later obtained from the authors or an openly archived plasmid table. Such a run would be a new prospectively pinned validation cycle, not a repair of this closed qualification.

## Publication consequence

The cyclin dataset cannot currently fill the pristine independent-confirmation requirement under the frozen representation contract. Together with the clean BindingGYM and ATGL qualification failures and the retrospective KRAS stress test, the bounded safe validation search is now closed without weakening any criterion.
