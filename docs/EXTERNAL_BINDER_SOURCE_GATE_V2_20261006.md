# External binder source gate V2 — 2026-10-06

Status: **prospective source/family gate frozen before V2 coordinate screening or any sequence-model score.** This is a new source version after the preserved T050/SAbDab2 failure; it does not reopen, relax, or backfill that failed cohort.

## Why a V2 gate is allowed

The first frozen external attempt ended with zero family-clean binder-specific examples carrying a physically eligible contact-retaining competing pose. T050 remains failed under its original thresholds. A parallel source audit subsequently identified new primary sources that were not part of the original frozen candidate pool. Any use of them therefore requires a new versioned gate before case-level geometry is inspected.

## Primary sources frozen for V2

### 1. Pierce Antibody Docking Benchmark 5.5

Official repository: `https://github.com/piercelab/antibody_benchmark`.

The source advertises 67 antibody-antigen cases with bound and unbound partners. V2 includes **all 67 manifest rows**, in source order, with no filtering by difficulty, antigen, antibody, or expected overlap. The exact Git commit, manifest bytes/hash, and every bound/unbound PDB byte/hash will be recorded at acquisition. Pierce is a native/reference source only; it does not by itself supply the required contact-retaining wrong-pose ensemble.

### 2. DeepRank-Ab dataset, Zenodo record 17911452

Official record: `https://zenodo.org/records/17911452`.

Pinned metadata observed before case-level inspection: dataset title `DeepRank-Ab dataset`, version `1`, publication date `2025-12-12`, CC-BY-4.0. `reference.tar.gz` is 96,421,980 bytes (Zenodo checksum `md5:45aff186894960c47c1b0178cbbc3da9`). The full balanced docking archive is ~18.1 GB and is **not** downloaded before family screening. V2 first acquires only metadata plus `reference.tar.gz`; all reference cases are screened. If clean cases exist and a bounded per-case/source-order extraction route is available, only those cases proceed to docking-pose acquisition. The full archive is not fetched merely to search for a positive result.

### 3. AF3-AQA, fallback pose source only

Official dataset: `https://huggingface.co/datasets/af3-aqa/af3-aqa`.

The source reports 391 antibody-antigen cases with 100 AF3 decoys per task1 case and CC-BY-4.0 licensing. AF3-AQA is **not** used for family selection unless Pierce/DeepRank-Ab fail to yield a bounded decoy route. If invoked, the exact dataset commit, release-case list and manifest are frozen first. AF3-predicted backbones are not assumed pose-only; only a separately derived rigid relative-pose transform onto unchanged native target/binder coordinates may qualify, under a new per-source physical protocol frozen before decoy geometry inspection.

## Frozen family/domain exclusion rule

The relation is unchanged from the first external screen and the project future-cohort gate: local BLOSUM62, gap open -10, gap extension -0.5, with a hit if either (a) >=30% identity and >=80% bilateral full-sequence coverage or (b) >=40% identity across >=40 aligned residues with >=80% shorter-sequence and >=40% longer-sequence coverage. A 0.40 length-ratio prefilter is permitted only as a compute optimization.

Every target chain and every binder chain is screened separately. Multichain antibodies are represented by heavy and light chains independently; any anchor hit on any binder or target chain taints the entire candidate. Candidate complexes are also transitively joined through homologous chains; a component is removed in full if any member touches an exclusion anchor.

Exclusion anchors are exactly the already-protected project sources used in the first screen: historical train/validation/final records, post-release/PR #6-related cohorts, the future cohort, and all 26 clean Dockground family components. Historical validation/final sequences/PDB IDs are exclusion-only; no model score or label from them is used.

## Frozen source-level coordinate rules

A case must have an experimentally resolved bound antibody/binder-antigen complex or an explicitly source-validated native complex. Generic PPIs are not relabeled as binders. Every accepted chain must have an unambiguous source chain map, canonical amino-acid sequence, and complete N/CA/C/O at all residues used later for design/pose mapping. Every source rejection is preserved.

For Pierce, bound-complex structures establish native coordinates. Unbound partner structures are reference conformers only, not wrong-pose negatives.

For DeepRank-Ab, reference/native structure semantics must be verified from the archive layout and source metadata before any docking model is used. Docking models are not selected by DeepRank-Ab score, DockQ, or another model output during family/pose eligibility.

## V2 stopping and continuation thresholds

- **Minimum family gate to attempt a binder-specific pose cohort: 5 clean binder-specific transitive family components.** Fewer than five may be reported as feasibility leads but do not authorize Gate C confirmatory baseline scoring.
- If >=5 clean components exist, choose the first five by lexicographically sorted stable source case ID for the bounded pose-development tranche. Additional clean components, if any, remain untouched as source/family confirmation candidates.
- Wrong-pose thresholds are **not** inherited silently from T050. Before any DeepRank-Ab or AF3-AQA candidate coordinates are inspected, a source-specific pose protocol must be committed that freezes native design-position definition, exact mapping requirements, clash/contact/interface-burden thresholds, distinctness rule, candidate count, and deterministic tie-break.
- If no bounded per-case decoy acquisition path exists, record an access blocker rather than downloading an unbounded multi-gigabyte archive or substituting model scores.
- If family screening leaves <5 clean binder-specific components, V2 fails before pose acquisition; do not relax the homology rule or expand the candidate set after seeing overlap outcomes without creating another prospectively versioned source gate.

## Guardrails

No ProteinMPNN, LigandMPNN, RedNet, AntiFold, ESM/PST, DeepRank-Ab predictor, AF3 confidence, DockQ-based selection, or successor output is used for V2 source/family eligibility. No architecture is specified or trained here. PR #5/#6 and the original final holdout remain untouched. Novelty claim: **NONE**.
