# Paired-target measured-data eligibility audit — 2026-10-08

**Status: FROZEN PRE-TRAINING DATA AUDIT, V2. Novelty claim: NONE. Original final holdout: UNTOUCHED.**

This audit counts **independent binder/domain family components**, not mutation rows, assays, structures, or target labels. It preserves the failed V6 protected-family gate, the V5 `0/270` pose gate, Anthropic V3 no-go, AbAgym family bottleneck, AB-Bind's three-system limitation, and the negative frozen AbDist result.

A concurrent recovery audit correctly recorded that the earlier V6 source freeze required **8 components** for a self-contained train/development/confirmation split and that V6 itself remained `V6_IQDI_NO_GO`. This V7 audit does not rewrite that negative checkpoint. It asks whether newly identified public sources can prospectively satisfy the missing family-count prerequisite under a new frozen source version.

## Eligibility question

Can we assemble a public, reproducible development corpus where the **same binder mutation or one-step sequence change** is measured against more than one interaction partner/target context, with enough independent domain families to test a target-specific interaction residual rather than merely fit one family?

For this audit, an eligible source must expose or reproducibly derive:

- exact WT/variant protein sequence or mutation identity;
- repeated target/partner contexts for the same variant/background;
- measured experimental interaction/fitness values, not model-generated labels;
- assay provenance and WT/control normalization sufficient to form within-assay mutation effects;
- a parent binder/domain identity for conservative family grouping;
- either experimental complex structures or a prospectively frozen, provenance-labeled structure-model route;
- public processed data or a public accession sufficient for deterministic source pinning.

Rows are never counted as independent families.

## Preserved existing negative/diagnostic sources

| Source | Preserved conclusion |
|---|---|
| V5 prospective structural families | 9 family components but `0/270` physically eligible LightDock competing poses; do not reopen or relax |
| V6 paired measured protected-family gate | failed under frozen rules; do not change threshold after viewing outcome |
| AB-Bind paired-target subset | 51 exact same-antibody mutations across only 3 systems (bH1 VEGF/HER2, CR1 BoNT/A1/A2, E2 MT-SP1/Epithin); useful diagnostic, not broad family evidence |
| Anthropic V3 | no clean small-mutation fixed-backbone per-residue route under frozen audit |
| AbAgym | many rows, very few antibody-mutated independent systems; rows are not families |
| AbDesign | 658 single-mutant rows but protected-family/overlap tainted; descriptive fallback only |
| AbDist on AbDesign | frozen result negative on the primary rank metric; preserved as diagnostic baseline |
| SEPIA | extremely attractive repeated VHH×SEP measurement geometry, but this project has not yet verified unrestricted downloadable raw pairwise matrix + mutant/pseudo-structure/family mapping; do not count it in the minimum public-family gate yet |

## Newly verified public repeated-partner sources

### 1. KRAS — one Ras-family binder/domain component

Weng et al., *Nature* 2024, DOI `10.1038/s41586-023-06954-0`.

- >26,000 KRAS variants assayed for folding/abundance and binding to six partners.
- Six target contexts include RAF1, PIK3CG, RALGDS, SOS1, DARPin K27 and DARPin K55.
- The study infers partner-specific binding free-energy changes plus a folding term, giving unusually clean quality-versus-interaction labels.
- Public processed fitness/free-energy tables: Supplementary Tables 4/5 and MAVEdb `urn:mavedb:00000115`; raw sequencing: SRA BioProject `PRJNA907205`; analysis code is public.
- **Family count here: 1**, regardless of six partners or thousands of variants.

### 2. JUN bZIP — one bZIP/coiled-coil binder/domain component

Bendel et al., *Nature Communications* 2024, DOI `10.1038/s41467-024-53195-4`.

- 32 JUN bZIP positions were mutated to every amino acid and assayed against the human bZIP interaction panel (54 bZIPs plus negative controls).
- After QC, 26,648 variant–partner pairs covering 580 unique variants and 52 quantified bZIP partners were reported.
- The published thermodynamic model explicitly separates mutation effects common across partners from partner-specific specificity effects. This is a direct prior-art collision with claiming that decomposition itself as novel.
- Public sequencing: GEO `GSE245326`; processed supplementary tables and code are public; representative AF complex models are deposited.
- **Family count here: 1**, not 52 or 54.

### 3. Myo3/Myo5 SH3 — one SH3-domain family component

Dibyachintan et al., *Nature Communications* 2025, DOI `10.1038/s41467-025-56597-0`.

- Complete single-amino-acid libraries for two 59-residue paralogous SH3 domains.
- Mutations were measured against eight interaction partners in four genomic/background configurations.
- Public processed functional scores are supplied in supplementary data; raw sequencing is in SRA BioProject `PRJNA1079703`.
- The same mutations show partner-specific and paralog-background-specific effects.
- **Family count here: 1** because the two SH3 paralogs are deliberately homologous and must remain in one transitive family component.

### 4. ParD3 antitoxin — one antitoxin/toxin family component

Aakre et al. / associated combinatorial specificity dataset; public GEO series `GSE153897`, with later co-evolution extensions.

- Complete `20^3 = 8,000` ParD3 variants at three specificity positions were measured against cognate ParE3 and non-cognate ParE2.
- Later work also measured the same 8,000 antitoxin variants against multiple ParE3 variants, providing repeated target contexts.
- Processed/public sequencing records are available through GEO and paper supplements.
- **Family count here: 1**, irrespective of the number of toxin target variants.

### 5. PDZ comparative maps — one PDZ-domain family component

*Seven complete comparative maps of allosteric mutations in a protein family*, *Nature Communications* 2026, DOI `10.1038/s41467-026-71005-x`.

- Five homologous human PDZ domains and seven interaction maps with 21,802 free-energy changes.
- At least two binder domains have repeated partner contexts: PSD95-PDZ2 with CRIPT/NMDAR2A and NHERF3-PDZ1 with UHMK1/DAP-1.
- The analysis uses a shared folding-energy term for a multi-target domain and partner-specific binding terms.
- Processed fitness and free-energy data plus AF3 structures are public at Zenodo record `15978782`; raw sequencing is ENA `PRJEB90582`; analysis code is public.
- **Family count here: 1** because all five domains are PDZ homologs.

### 6. ATGL — one ATGL/patatin-family component

Kohlmayr et al., *Nature Communications* 2024, DOI `10.1038/s41467-024-46937-x`.

- >4,000 programmed single substitutions in ATGL were profiled against five regulatory partners: CGI-58, G0S2, PLIN1, PLIN5 and CIDEC.
- The library uses A/K/E/L substitutions rather than full 20-AA saturation, so it is a **partial-alphabet** supervision source.
- The study explicitly identifies partner-selective switch mutations and validates a subset by co-IP while checking expression.
- Source/processed data are supplied with the article; associated proteomics data are public under ProteomeXchange `PXD049436`.
- **Family count here: 1**.

### 7. NF2/Merlin — one FERM-domain family component

Moesslacher et al., *Life Science Alliance* 2023, DOI `10.26508/lsa.202302043`.

- >2,000 programmed NF2 single-amino-acid substitutions were tested against four conformation-dependent partners/readouts: KDM1A, EMILIN1, PIK3R3 and the NF2 C-terminal domain.
- The library systematically substitutes NF2 positions with A/K/E/L; it is another **partial-alphabet** source, not full 20-AA supervision.
- The same variants are compared across interaction partners, and a validation matrix identifies partner-selective versus broad interaction effects.
- The article is CC BY 4.0 and raw sequencing is public at ENA `PRJEB57973`.
- These readouts probe interaction/conformation, not direct equilibrium affinity, so source-specific semantics must be preserved.
- **Family count here: 1**.

### 8. Influenza broadly neutralizing antibodies — one conservative immunoglobulin/HA component

Phillips et al. / later Shanker et al. reuse of CR9114 and CR6261 measured landscapes.

- CR9114 combinatorial variants were measured against multiple influenza HA contexts; CR6261 against two HA contexts.
- The existing V6 inventory already pinned 65,093 exact paired CR9114 sequence measurements across H1/H3 and 1,812 exact paired CR6261 measurements across H1/H9.
- Expression measurements exist in the original experimental work and complex structures are available for several antibody–HA pairs.
- These data are valuable, but under the project's conservative transitive domain-family rule the antibody/HA systems should be treated as **one immunoglobulin/HA family component**, not two independent antibody families.
- Existing AB-Bind systems should not be added as three more independent families unless the deterministic family graph actually separates them; a coarse immunoglobulin family grouping is the safer preregistered default.

## Conservative provisional family count

Before any sequence-identity/domain clustering script is run, the public sources above provide these deliberately coarse provisional components:

1. Ras/KRAS
2. bZIP/JUN
3. SH3/Myo3-Myo5
4. ParD antitoxin
5. PDZ
6. ATGL/patatin
7. NF2/Merlin FERM
8. immunoglobulin/HA and related antibody diagnostics

There are therefore **8 provisional repeated-partner family components**, of which **7 are non-antibody**. This reaches the *numerical* eight-component threshold recorded in the V6 source freeze for a self-contained train/development/confirmation design.

That threshold is **not yet scientifically passed**. The count can fall after deterministic binder/target family linkage, structure availability, protected-history overlap, mutation mapping, assay QC or license/access checks. Training remains unauthorized until those checks are materialized and committed.

## Eligibility verdict

**PROVISIONAL PASS TO DETERMINISTIC FAMILY/STRUCTURE MANIFEST; NOT YET PASS TO TRAINING, NOVELTY OR PERFORMANCE CLAIM.**

The earlier V6 conclusion "zero clean paired components under the protected V6 screen" remains true for V6. The new V7 result is a separate prospective source expansion: the literature/public-data audit now identifies enough *candidate independent domain families* to justify doing the expensive deterministic sequence/family/structure eligibility work instead of stopping at the antibody-only gate.

The key caveat is that several sources differ strongly in assay physics, alphabet coverage and structure provenance, so raw labels must never be pooled as if they shared an absolute affinity scale.

## Predeclared harmonization rules

- Fit/use only **within-assay normalized mutation effects** or target differentials; never merge raw assay magnitudes across studies.
- For a mutation `wt -> a` in target `t`, define `d(i,a,t)=y(mut,t)-y(wt,t)` using that source's valid direction and censor/QC rules.
- For two targets measured in the same source/background, use `D(i,a;t1,t0)=d(i,a,t1)-d(i,a,t0)` as the primary interaction-specific endpoint where possible.
- When a source supplies a validated thermodynamic decomposition (KRAS, JUN/bZIP, PDZ), preserve its folding/global and partner-specific terms as separate labels; do not silently recompute incompatible pseudo-affinities.
- For combinatorial landscapes, create one-step mutation edges only between sequences differing by one amino acid in the same genetic background; compute the same edge in multiple target contexts before forming a target differential.
- ATGL and NF2 A/K/E/L subsets are sparse-alphabet sources: unmeasured amino acids contribute no assay loss and cannot be treated as negatives.
- Predicted structures must be tagged as predicted; experimental and modeled complexes are never conflated.
- Design positions and source inclusion/exclusion are frozen before model scores are inspected.

## Split rule to implement next

Construct a graph whose nodes are assay systems and whose edges connect systems sharing a binder domain family **or** a target domain family under the frozen sequence/domain homology rule. Outer folds are connected components of that graph. A valid held-out component must therefore expose neither its binder family nor its target family during training/model selection.

No original CIGAT exposed validation/final-holdout record may be used for selection. Historical anchors are exclusion-only.

## Highest-value next action

The machine-readable V7 source inventory now records all eight provisional components. Next, materialize source bytes/immutable revisions, canonical sequences, mutation maps, structure provenance, protected-overlap checks and the transitive binder+target family graph. If that deterministic screen returns fewer than eight clean components, preserve the failure and downscope rather than weakening the threshold.