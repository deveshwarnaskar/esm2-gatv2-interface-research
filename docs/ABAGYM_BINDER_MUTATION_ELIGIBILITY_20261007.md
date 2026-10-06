# AbAgym metadata-only eligibility screen — 2026-10-07

Status: source-screen evidence, **no variant score or model output inspected**. Source pinned to upstream `3BioCompBio/Abagym@87af82ad68bb90921e15fb8b79c7bcb1d05b23d3`, file `AbAgym_metadata.csv` (Git blob `b9e1a532b031c6ff89a961a1926fa8ec36e6877e`). The source README describes ~324,000 nonredundant mutation rows and 36,541 interface mutation rows, but mutation *record count* is not independent binder family count.

## Machine-verifiable metadata counts

- 68 rows total. `DMS_on=antigen`: **63**. `DMS_on=antibody`: **5**.
- Five binder-mutated rows, from the metadata only:
  - `Ang2_2017_G6`, target Ang2, template 4ZFG;
  - `VEGF_2017b_G6`, target VEGF, template 4ZFF;
  - `EGFR_2013_Cetuximab`, target EGFR, template 1YY9;
  - `lysozyme_2019_D441`, target lysozyme, template 1MLC;
  - `HER2_2021_trastuzumab`, target HER2, template 8PWH.
- The two G6 rows use the same named antibody against different targets. Thus there are **at most four distinct named binder systems**, before sequence/domain clustering and protected-source exclusion; the number of clean independent family components may be lower.
- Metadata lists 13 antigen name labels, but 30 rows use the COVID-19 label, 15 HIV, etc. These counts are not independent antigen families. This file does not contain a paired binder-mutant × antigen-mutant measurement matrix. The two directions occur in different assays/systems unless a cross-source matched-pair join is independently verified.
- The [official README](https://github.com/3BioCompBio/Abagym) explicitly warns that DMS scores are heterogeneous assay-dependent quantities, **not direct measured affinity changes**; use is noncommercial only. Its current count differs from earlier preprint wording. The repository lists full and nonredundant CSVs plus PDB archive; verify license per downstream use.

## Decision

AbAgym is **not by itself** a multi-family measured binder-mutation training/confirmation source for the proposed five-family interaction-specific sequence-design gate. It may furnish limited experimental antibody-mutation controls and broad antigen escape challenge cases after cross-source deduplication, assay-direction handling and chain/domain screening. In particular 1MLC occurs in the Pierce case manifest, so direct PDB overlap is known; no other absence of overlap is inferred from IDs alone. Do not use antigen-mutant escape scores as labels for binder amino-acid substitutions or claim 68 independent binder systems. Do not infer candidate model superiority from this source screen.

### Reproducibility

Read only the pinned `AbAgym_metadata.csv`; split lines, parse the `DMS_on` column, group by the 68 metadata record IDs and named antibody. This uses published source metadata and no case-level `DMS_score`. Independent sequence/domain and historical anchor screening is still required.

**Facts:** 68 / 63 antigen / 5 antibody metadata rows, at most four named binder systems.

**Failures:** AbAgym alone cannot clear the proposed ≥5 independent binder-family assay gate; no paired mutation matrix established.

**Hypothesis:** a cross-source assayed cohort could still support a narrower interaction-specific test.

**Novelty claim:** NONE.

## Companion assay-source and baseline access update

The official [AbDesign download page](https://naturalantibody.com/ab-design/) offers wild-type/mutant structures and experimental single-mutant binding data to noncommercial entities for noncommercial research via its download link. The original [AbDesign paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12520099/) reports **672** single-point observations across seven antigens/two antibodies each; the later [antigen-aware inverse-folding benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC13140557/) says **658** in its selected analysis. These are differing cohorts/reporting, not evidence of data error: obtain the archive, pin exact version and reconcile inclusion criteria before a baseline. Neither is an independent 672-family cohort.

[AbDist (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13003853/) is a simple local-sequence-fragment k-nearest-neighbor mutation-effect predictor, with source code linked by the paper. It reports cross-dataset generalization often near random and warns that shared PDB structures between ostensibly different datasets can inflate transfer. Although AbDist does **not** output a target- and pose-conditioned 20-AA design distribution, include a matched sequence-only assay baseline when training/testing a mutation-effect head. Full-complex inverse folders are still mandatory primary design baselines.
