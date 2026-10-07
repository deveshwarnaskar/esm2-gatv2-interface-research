# V7 public repeated-partner source materialization — 2026-10-08

**Status: DURABLE SOURCE/MAPPING CHECKPOINT. Novelty claim: NONE. Full multi-family training: NOT YET AUTHORIZED.**

This checkpoint follows the frozen exact-mechanism audit, paired-target data audit and target-differential residual architecture specification on `research/exact-interaction-mechanism-audit-20261008`. It materializes one public family deeply enough for a training-only alignment/objective dry run and pins public code revisions for additional sources. It does not reopen PR #5, PR #6, V5/V6 negative gates, the exposed historical validation split or the original final holdout.

## 1. PDZ source: byte-pinned and independently reproduced

Source: *Seven complete comparative maps of allosteric mutations in a protein family*, Nature Communications (2026), DOI `10.1038/s41467-026-71005-x`.

Pinned public analysis-code revision:

- `lehner-lab/PDZ_homologs@657054dda770465c108869e2b68e7035713c14b4`

Public source identifiers:

- raw sequencing: ENA `PRJEB90582`;
- processed/structure archive: Zenodo `15978782`;
- Supplementary Data 2 SHA256: `28c37b49e971397c266b1c522d52a18d804c7b760a21a735f368ef7f25ae852d`;
- Supplementary Data 5 SHA256: `49e3bfacb44ba4206c8dba72d6e6202e38a97a90ec0d7ce4a270ba13bb36c1cc`.

`Supplementary Data 2` explicitly gives the assayed PDZ amino-acid sequence, binder identity/domain and binding partner. `Supplementary Data 5` gives mutation identity plus source-inferred folding (`AbundancePCA`) or binding (`BindingPCA`) `ddg`, uncertainty and structural annotations. The audit script verifies the two workbook hashes before parsing.

### Exact same-substitution repeated-target coverage

The deterministic aggregate at `results/v7_pdz_repeated_partner_audit_20261008/aggregate.json` verifies two repeated-target binder systems, but they belong to **one PDZ family component** and therefore count as one outer-family unit.

#### PSD95-PDZ2

- assayed binder: `P78352`, PDZ2, 90 residues;
- targets: CRIPT (`Q9P021`) and NMDAR2A (`Q00959`);
- `1,686` exact `(WT amino acid, position, mutant amino acid)` substitutions measured in both target contexts;
- all `1,686` also have source folding/abundance `ddg` coverage;
- 90 positions and all 20 mutant amino-acid identities are represented;
- target-differential binding `ddg` (`CRIPT - NMDAR2A`) has mean `0.0395669`, sample SD `0.359031`, median absolute difference `0.146220`, 95th-percentile absolute difference `0.799981` kcal/mol;
- `628/1,686` exact shared substitutions have absolute target differential above `0.2` kcal/mol;
- folding/abundance `ddg` correlates with the two target-specific binding `ddg` values (`r≈0.528` and `r≈0.532`) but much less with their target differential (`r≈-0.134`).

#### NHERF3-PDZ1

- assayed binder: `Q5T2W1`, PDZ1, 106 residues;
- source table names one partner `DLGAP1/2/3/4` (`Q9D415`) while the mutation-library identifier uses `dap-1`; the audit preserves this naming discrepancy rather than silently rewriting it;
- second target: UHMK1 (`Q8TAS1`);
- `2,009` exact substitutions measured in both target contexts;
- all `2,009` also have source folding/abundance coverage;
- 106 positions and all 20 mutant amino-acid identities are represented;
- target-differential binding `ddg` has mean `0.0380675`, sample SD `0.354759`, median absolute difference `0.160239`, 95th-percentile absolute difference `0.775981` kcal/mol;
- `860/2,009` exact shared substitutions have absolute target differential above `0.2` kcal/mol;
- folding/abundance `ddg` correlates with each target-specific binding `ddg` (`r≈0.644`, `r≈0.519`) but only weakly with their target differential (`r≈0.158`).

These observations make PDZ a strong **one-family identifiability/alignment dry-run source**: it directly supports the same-substitution, multiple-target endpoint and separately measured folding/quality signal. They do not establish independent-family generalization.

## 2. JUN/bZIP source: code revision pinned, measurement bytes not yet materialized here

Public analysis repository: `gdiss/JUN_specificity`.

Pinned code revision:

- `7f8eb6e6a55da5c96be49082e0ac23179db809e3`

The repository describes the analysis for the JUN partner-specificity study and is MIT licensed. The repository's `000-data/` directory contains assay-design/barcode/property tables, while raw sequencing is associated with GEO `GSE245326`. The published experiment is an especially important prior-art collision because the complete JUN bZIP single-amino-acid scan was measured across a broad partner panel and its thermodynamic model separates partner-common from partner-specific mutation effects.

For V7, JUN remains **candidate-pass for source materialization**, not yet an approved structure-conditioned training family: the exact processed measurement snapshot, mutation map and prospectively frozen target-structure route still need to be pinned.

## 3. SEPIA public-data gate remains blocked

SEPIA is scientifically attractive because its Round 2 design contains repeated single-mutant VHH × synthetic-epitope measurements at very large scale. However, this audit still did not locate a public, unrestricted raw pairwise matrix plus exact mutant identity, pseudo-structure/provenance and family mapping sufficient for deterministic reproduction. Public communication from the authors directs researchers interested in training datasets to contact the organization.

Therefore SEPIA remains:

`BLOCKED_FROM_MINIMUM_PUBLIC_REPRODUCIBLE_GATE_PENDING_RAW_MATRIX_AND_STRUCTURE/FAMILY_MAPPING`.

This is **not** a statement that the data cannot be obtained; it means the project cannot count publication-level row totals as reproducible training families without a pinned public or explicitly provided source.

## 4. Mechanism code added before training

The existing counterfactual residual scaffold now includes explicit mechanics required by the frozen target-differential experiment:

- weighted across-target centering of `[target, binder position, 20-AA]` residual logits;
- vectorized `u(mutant)-u(WT)` extraction for measured substitutions;
- same-mutation target-differential scoring;
- validation that target-independent mutation effects cancel in the differential;
- differentiability and invalid-weight tests.

Focused tests pass (`14 passed`). This is implementation of the frozen experiment contract, not evidence that the architecture works and not a novelty claim.

## 5. Decision

**PDZ decision:** `PASS_FOR_ONE_FAMILY_ALIGNMENT_AND_OBJECTIVE_DRY_RUN_ONLY; NOT SUFFICIENT FOR FAMILY-GENERALIZATION EVIDENCE`.

**Project decision:** the conceptual target-differential residual architecture remains frozen **for experiment only**. No architecture is yet proven novel or superior. Full training remains gated on deterministic source/structure/family manifests for enough independent connected components and matched baseline readiness.

## 6. Next action

1. run a PDZ training-only alignment/objective dry run to validate 20-AA indexing, WT/mutant mapping, target centering, quality-label separation and sign conventions without treating PDZ as a held-out success;
2. materialize additional independent families (JUN/bZIP, KRAS, SH3, ParD, ATGL) with exact source revisions/hashes and target-structure provenance;
3. build the transitive binder-domain **or target-domain** family graph and freeze outer connected components;
4. only then launch the matched family-held-out architecture/baseline experiment under the already frozen success gate.
