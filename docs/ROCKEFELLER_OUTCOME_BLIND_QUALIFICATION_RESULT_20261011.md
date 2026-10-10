# Rockefeller outcome-blind final-family qualification — result — 2026-10-11

**FINAL STATUS: `ROCKEFELLER_OUTCOME_BLIND_QUALIFICATION_PASS`. No antibody-escape outcome value was opened. The original protected PINDER test remains sealed.**

The final bounded candidate pool was frozen before any target outcome access. BindingGYM failed the exact-same-mutable-sequence / at-least-three-context requirement without opening its per-assay DMS tables, leaving the Rockefeller SARS-CoV-2 RBD monoclonal-antibody escape collection as the second and final candidate in this evidence-closure cycle.

The successful outcome-blind qualification ran in GitHub Actions run `38079902519` at commit `51604c330a52417b2e567de76d3bdf8ee12676be`. Artifact `final-holdout-rockefeller-outcome-blind-qualification` has ID `11678784952` and digest `sha256:740c01461934f7efabb00586bedde9565afe405cec178bfbe412018f6992a917`.

## Frozen source identity

- Rockefeller analysis repository: `jbloomlab/SARS-CoV-2-RBD_MAP_Rockefeller`
- pinned commit: `5cda2577fe4245040aef629f57a064124da2bc20`
- RBD library repository: `jbloomlab/SARS-CoV-2-RBD_DMS`
- pinned library commit: `14a3beb05df714e9881685871852b825d79d1b9c`
- shared RBD reference length: `201 aa`
- RBD protein SHA-256: `972413b8ebdc7b949096f27ba93f0cda5c67d4085728144eb08c82c9d34eef94`
- designed canonical single-amino-acid identities: `3641`
- sorted mutation-identity list SHA-256: `8cfbd2019eff1ca7439d95f1eb8e1b2dbcdb5c3ff11a5b94b1e004ff46f26315`

Seven prespecified antibody contexts qualified: `C105`, `LY-CoV016`, `C144`, `C002`, `C121`, `C135`, and `C110`.

All seven share the same mutable RBD library and have distinct partner representations recoverable from source-declared structures without using escape measurements. RCSB polymer FASTA was used for the exact source-declared PDB entries. The single deposited `X` in the C105 representation is preserved literally under the pre-outcome ambiguity amendment; no residue was guessed or imputed.

## Frozen target choice

Before any escape table was opened, the target rule was frozen as:

> sort antibody identifiers by `SHA256(UTF-8 identifier)` and choose the first.

This deterministically selects **C144** as the protected final target context. The six source contexts are `C105`, `LY-CoV016`, `C002`, `C121`, `C135`, and `C110`.

The target choice was therefore not made using binding/escape performance, sequence proximity, structural proximity, mutation coverage, or any model score.

## Partner sequence pins

| Context | PDB | representation length | SHA-256 | deposited X |
|---|---|---:|---|---:|
| C002 | 7K8S | 450 | `3218a9a3f938d5d7d85f26d8d4947f89dece3c608f4bf3194e68200a9cfae045` | 0 |
| C105 | 6XCN | 447 | `a4ff656580a7ed756fc761e34e688495711d97298b17e279618c675fc533c6f8` | 1 |
| C110 | 7K8V | 454 | `2f1da765c5b28080d282269c5ce678260b2d570014723e56c562a285761660fa` | 0 |
| C121 | 7K8X | 457 | `810a8c7581ed2d540ea7cf7664229d57fee347c29deded0b6810e4b398e7c3fe` | 0 |
| C135 | 7K8Z | 445 | `6e06d9a25cd7e7da733dcb2c812cc560cfe17c32b8385718466cbebab44ba0c1` | 0 |
| C144 | 7K90 | 459 | `c528b2213fe044b92b5b11a7c5238725004eebe06a625f6c8231d9be2e779560` | 0 |
| LY-CoV016 | 7C01 | 450 | `a8ceaf05e5efc7618987abb21791d64cd5b8d087a37a2e74c6124ba6504851` | 0 |

The sequence-distance rule remains normalized unit-cost Levenshtein divided by the maximum sequence length. `X` is treated as the literal deposited symbol.

## Integrity history

Two earlier qualification attempts stopped on source-format issues before any outcome access. The first found that the repository-modified `7c01_single.pdb` lacked the required `SEQRES` records, so sequence provenance was amended to the official RCSB polymer FASTA for the same PDB entry. The second identified the single deposited `X` in C105 and stopped rather than imputing it. A third run passed all substantive scientific checks but exposed a boolean bookkeeping bug (`target_outcome_opened=false` had been included directly in an `all()` expression); that software-only defect was fixed and the unchanged qualification was rerun successfully.

These repairs changed no candidate family, target identity, mutation library, outcome, calibration budget, metric, threshold, or model rule.

## Outcome file remains sealed

The Rockefeller repository declares the mutation-level published endpoint as `mut_escape_frac_epistasis_model` in `results/escape_scores/escape_fracs.csv`, using `library == "average"` for the published averaged landscapes. At the pinned source commit the Git LFS pointer is:

- object SHA-256: `45c720c9287c05d8855457447093e17b5922502e11d4a99942ccf9386714f409`
- size: `34295963` bytes

Only this LFS pointer metadata has been read. The underlying 34.3 MB outcome object has **not** been downloaded or inspected yet.

## Decision

The Rockefeller seven-antibody RBD panel is now the prospectively selected external final-confirmation family for V49 RA-SACT. The next allowed action is to commit and validate the complete V48-compatible preregistration—including the exact 19-label support rule, RA-SACT/ACST selection algorithm, matched baseline, evaluation cohort, block bootstrap, and exhaustive PASS/INCONCLUSIVE/FAIL/ABORT interpretation—**before** downloading the outcome object.

This family was selected after development but before its target outcomes were inspected. It must be described that way in the manuscript; it is not an inception-time holdout and does not convert the V49 components into novel mathematics.
