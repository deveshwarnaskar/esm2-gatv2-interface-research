# V36 raw-operator SH3 stress test — freeze before scoring

Own branch: `research/independent-exact-sact-sh3-gate-20261010`, based on `52ea95af4ffbdf400d65a829216c525654d0c42e`. All remote heads were inspected first. Concurrent V37-r1 at `d7286e1bc1fcf75caf0b49405d7c35edecdc2c1a` remains untouched. All previous positives/negatives and PR #5/#6 are preserved. The protected original final holdout stays sealed.

## Honest status and source acquisition checkpoint

**Original byte-identical sequence-table replication: BLOCKED BEFORE SCORING.** The original TSV with SHA-256 `424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30` is not tracked in the authoritative repository tree. Available frozen reports give its hash and partner lengths but not its bytes. Source lookup and bounded serialization recovery did not recover that hash. No substituted file is declared equivalent to it; the original blocked attempt is retained.

**This separate test: pre-scoring frozen development stress test of the exact V36 raw-MSE weighting operator, with independently pinned canonical sequence metadata.** It is not completion of concurrent V37's original TSV protocol. Previous SH3 family scores and the JUN matched-control gain have already been read. Therefore this is a new frozen calculation on a reused, biologically independent development family, not an untouched/blinded confirmation set.

## Public data and exact pins

Dibyachintan et al., DOI `10.1038/s41467-025-56597-0`, BioProject `PRJNA1079703`; author repository `Landrylab/Dibyachintan_et_al_2024@f6fbf472f0a23708d8771f00e1d1e17a5247107a`.

Exactly eight `datasets/dms_functional_score/*_MYO3_Myo3.dat` source files, with Git blob and SHA-256 hashes in `research/exact_sact_sh3_20261010/dms_source_hashes.json`. Their computed Git blob hashes match the immutable public tree. Response is native `dF`, a growth-derived functional interaction effect, not Kd or binding ddG. Use the exact existing loader and float32→float64 conversion, positions 1..58, 19 non-WT amino acids per site, 8 physical partner contexts; expected 1,102 mutations/partner and 8,816 measured entries. Global position-59 exclusion is unchanged. Do not switch datasets or cohorts after QC or scores.

Canonical partner records were retrieved from UniProt REST, taxon 559292. Exact physical mapping and published lengths:

| Partner | UniProt accession | Length |
|---|---|---:|
| Aim21 | P40563 | 679 |
| Arc18 | Q05933 | 178 |
| Bbc1 | P47068 | 1157 |
| Bzz1 | P38822 | 633 |
| Lsb3 | P43603 | 459 |
| Osh2 | Q12451 | 1283 |
| Pan1 | P32521 | 1480 |
| Srv2 | P17555 | 526 |

All sequences match the independently fetched UniProt TSV/JSON records, are canonical, match previously published partner lengths, and have last sequence-update dates between 1990 and 2008. Exact accession/sequence/entry versions and response digests are committed in `sequence_versions.json`. Commit the actual outcome-free TSV bytes, SHA-256 **`3c2d8f59c9304b1821cd3b67ef7821fd80077ab68d4833531a2f7cff645ba7f3`**, before scoring. This establishes this test's source provenance, without asserting byte equivalence to the original missing TSV.

Frozen helper/script hashes are in `dependency_pins.json` and `implementation_hashes.json`. Existing V19 source is imported only for source loading and metric helpers; no V19 model, fit or confirmation is rerun.

## Operator and access

For source sibling s, new partner h and permitted calibration mutations C:

\[
d_{raw}(s,h)=|C|^{-1}\sum_{j\in C}(Y_{sj}-y_{hj})^2,
\quad d_{seq}(s,h)=\frac{\mathrm{Levenshtein}(S_s,S_h)}{\max(|S_s|,|S_h|)},
\]
\[
w_s=\frac{\exp[-d_{raw}(s,h)/\tau-\beta d_{seq}(s,h)]}{\sum_u\exp[-d_{raw}(u,h)/\tau-\beta d_{seq}(u,h)]},
\quad \widehat y_{hj}=\sum_s w_sY_{sj}.
\]

Raw support MSE, division by tau and sequence-distance definition are exactly V36. Unit tests compare the reusable component directly with the pinned V36 predictor. No centered-support substitution is allowed. Full-length partner proteins are used here; unlike JUN's homologous bZIP domains, this representation is sequence-diverse and often nonhomologous.

Four outer folds unchanged: (Aim21,Lsb3), (Arc18,Osh2), (Bbc1,Pan1), (Bzz1,Srv2). Each fold has six source siblings and two held partners. Select six highest source-only variance sites as V26; only first site supplies 19 measured calibration mutations. Exclude all six anchor sites from evaluation, leaving 52 sites × 19 = 988 query mutations/partner, disjoint from calibration. Record actual source/held identities, indices and counts, and abort any violation.

## Models and train-only selection

- **SACT_RAW:** tau `{0.1,1,10,100}`, beta `{0,0.5,1,2,4,8,16}` in tau-major order.
- **MATCHED_NO_SEQUENCE:** same raw support MSE, same tau grid, beta=0; select its own tau by the identical inner protocol.
- **SEQUENCE_ONLY:** softmax(-beta*d_seq), beta `{0.5,1,2,4,8,16}`; zero new-partner assay measurements.
- **SIMPLE_SELECTOR:** exact V26 family, independently selected using its original training-only protocol; macro panel Spearman expected `0.7661099865047234`, tolerance 1e-12.
- **CONSENSUS:** exact source mean; expected `0.7576501349527665`, tolerance 1e-12.

For each outer fold select by leave-one-training-partner-out inner validation, maximum mean 19-AA panel Spearman across remaining 52 sites. Recompute variance anchors using only the inner source partners. Fixed candidate order breaks ties. No early stopping, tuning after scores, learned embedding, alternate domain selection, fallback or source change.

## Metrics, bootstrap and strict gate

Report per-panel, per-partner and macro Spearman, top-1 and top-3 recovery. Primary uncertainty is **paired resampling of the eight held-out partner identities**, 20,000 replicates, seed 20261010, percentile 95% CI. Every arm uses the same resampled partner indices, preserving all panels within a sampled partner. Do not describe fixed-partner site resampling as a partner bootstrap.

PASS requires all:

1. SACT_RAW absolute Spearman CI lower >0.
2. SACT_RAW−SIMPLE_SELECTOR CI lower >0 and at least 5/8 partner wins.
3. beta>0 selected in at least 3/4 outer folds.
4. SACT_RAW−MATCHED_NO_SEQUENCE CI lower >0.
5. SACT_RAW−SEQUENCE_ONLY CI lower >0.
6. Both exact V26 baseline macro reproduction checks pass.
7. Source hashes and actual 19-calibration/52-evaluation-site disjointness checks pass.

Failure is retained. Secondary metrics cannot rescue the primary gate. A PASS only supports this operator under these assay/source conditions; it does not establish worldwide novelty, a validated normalized 20-AA design distribution, or improved de-novo binder experimental success. Novelty claim: **NONE**. Original final holdout: **SEALED**.
