# V49 RA-SACT — ATGL outcome-blind qualification result — 2026-10-11

**STATUS: `ATGL_QUALIFICATION_FAIL_AMINO_ACID_SCORE_NOT_AUTHOR_DEFINED`. V49 scoring was NOT run.**

The qualification protocol was frozen in `docs/V49_ATGL_OUTCOME_BLIND_QUALIFICATION_FREEZE_20261011.md` before the released ATGL outcome workbooks were downloaded or inspected.

## Pinned released objects

- Supplementary Data 2 SHA-256: `01dc9bd9ad44c1069cf3eb4d8117163f2d3991838e7338a98c95b3ed6d40ff29`
- Source Data SHA-256: `ceb01631200056837c4b8d35340bf6ae972076dda85ff9d51818345caca42679`
- outcome-blind qualification workflow: GitHub Actions run `38141488653`
- artifact: `v49-atgl-outcome-blind-qualification`
- artifact ID: `11703202871`
- artifact ZIP SHA-256: `e032640fb9a1af318fec5f9d925cbbf1e8e4b8cb5e960927f362e9cc4ec362ba`

No score magnitudes were emitted by the qualification probe.

## What qualified

The public study is biologically and structurally close to V49's desired setting:

- one common mutable protein, full-length human ATGL;
- five distinct interaction contexts (`CGI-58`, `G0S2`, `PLIN1`, `PLIN5`, `CIDEC`);
- thousands of programmed single-amino-acid perturbations;
- all five contexts represented in the released source material;
- the candidate had not been found in repository history before the freeze.

## Why the frozen qualification fails

The source-data profile used for Figure 2A is released at **codon resolution**. For each programmed amino-acid substitution class (`A`, `E`, `K`, `L`), the experiment contains two synonymous codons, e.g. `A::GCA` and `A::GCT`, and the released combined profile stores codon-specific perturbation calls/counts.

Therefore a single amino-acid substitution such as `position -> A` does not have one author-defined scalar profile value per interaction context in the released Figure 2A table. Producing an amino-acid-level landscape would require introducing an aggregation rule across the two codons (for example mean, max, sum, or consensus).

The pre-outcome freeze explicitly required a stable single-amino-acid variant identity with an author-defined combined score, and stated that qualification must fail if duplicate/replicate resolution requires a new audit-defined value choice. No such amino-acid aggregation rule was frozen before workbook access.

Accordingly, **we do not invent one now**.

## Decision

`ATGL_QUALIFICATION_FAIL_AMINO_ACID_SCORE_NOT_AUTHOR_DEFINED`

- V49 target scoring: **NOT RUN**
- target outcomes used for model selection: **NO**
- protocol relaxed after inspection: **NO**
- protected original holdout opened: **NO**
- V49/V50 architecture changed: **NO**

ATGL remains a scientifically interesting future benchmark, but using it would require a new prospectively defined codon-to-amino-acid aggregation protocol. That would be a separate validation study, not a repair of this frozen qualification cycle.
