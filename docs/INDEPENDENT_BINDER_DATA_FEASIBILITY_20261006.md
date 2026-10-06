# Independent binder-data and wrong-pose feasibility audit — 2026-10-06

Status: **score-blind source/metadata audit only**. No successor model was constructed, trained, scored, selected, or modified for this audit. No GitHub Actions workflow was launched. No original PR #5 validation or final-holdout record was used.

This report was prepared on a separate branch created from commit `1bdbe064038ba3f8823cda64a8a155fd3125fa01`. It does not change the frozen successor cohort, split, cache, architecture, objectives, or stopping rules.

## Frozen project boundary read before this audit

The following repository records were read before source selection:

- `docs/DOCKGROUND_SUCCESSOR_MECHANISM_SPLIT_20261005.md`
- `docs/SUCCESSOR_MECHANISM_PILOT_CONFIG_20261005.md`
- `docs/SECOND_COLLISION_AUDIT_V0_20261005.md`
- `docs/ATTACHED_NOVELTY_REPORT_RAPID_DECISION_20261005.md`
- `results/successor_compute_eligibility_20261005/README.md`
- `results/successor_pilot_cache_20261005/README.md`

The frozen mechanism cohort remains 27 complexes: 20 training records and 7 development records in 6 development family components, drawn from 26 clean family components total. The frozen P0/geometry cache covers 447 design positions. The cache explicitly records `successor_model_constructed=false` and `successor_training_run=false`. This audit does not modify those records or infer any successor result from the cache.

The independent-data requirement from the frozen protocol is therefore interpreted narrowly: find data that could support a later, separately frozen confirmation using a different decoy/pose source, while preserving family separation and avoiding any model-derived selection signal.

## Source limit and evidence rule

Exactly three public primary/official resources were inspected. Only source metadata, documentation, current database statistics, and a small number of public entry/download pages were inspected. No candidate complex was passed through a model. Undocumented or unverified fields are marked **UNKNOWN** rather than inferred.

## Evidence table

| Source | Binder specificity | Native structure / backbone | Wrong poses | Independent decoy method | Family-screen feasibility | Access / license | Binding labels | Main blockers | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| **PINDER 2024-02** — docs: https://pinder-org.github.io/pinder/readme.html ; primary paper: https://www.biorxiv.org/content/10.1101/2024.07.17.603980v2 ; code: https://github.com/pinder-org/pinder | **Generic protein-protein interactions**, not a binder-design dataset. PINDER derives PPIs from PDB biological assemblies/contact criteria; test/validation filtering includes a physiological-contact filter, but this is not equivalent to an experimentally validated designed binder or measured binding assay. | **YES.** Ground-truth dimer structures and holo monomers are provided; apo and AFDB monomers are available for subsets. Receptor/ligand chain identities are represented in the index. | **NO controlled wrong-pose ensemble supplied by the dataset itself.** Apo/predicted monomers are alternative monomer conformations, not same-target incorrect docked poses. Wrong poses would need independent generation. | **NOT SUPPLIED for this use.** A prospective non-Dockground docking procedure would have to be frozen before generation. | **HIGH for screening metadata.** Index fields include PDB ID, receptor/ligand UniProt IDs and interface/chain cluster identifiers; PINDER also exposes structural/sequence annotations. Both chains still require explicit cross-project family/domain screening. | Public download. Current docs describe ~1.04 TB complete data for release `2024-02`. The code repository is Apache-2.0; a dataset-specific redistribution/license statement was **not verified** on the inspected dataset pages, so dataset license is **UNKNOWN** for this audit. Underlying PDB/AFDB source terms must also be respected. | Systematic experimental affinity/binding labels: **UNKNOWN / not established by inspected PINDER documentation**. | Generic PPIs rather than validated binders; no controlled wrong poses; large storage; role semantics are receptor/ligand rather than binder/target; backbone completeness at proposed design residues must be checked; historical/PR #6/Dockground family collisions must be screened. | **CONDITIONAL** for a generic independent structural cohort; **NOT READY** as binder-specific confirmation. |
| **SAbDab2** — home/license: https://sabdab.opig.stats.ox.ac.uk/ ; about/downloads: https://sabdab.opig.stats.ox.ac.uk/about ; current stats: https://sabdab.opig.stats.ox.ac.uk/statistics | **Binder-specific.** SAbDab2 collects experimentally determined antibody structures and antibody-antigen complexes. This is the strongest inspected source for true binder/target semantics. The cleanest match to the existing single-binder-chain workflow would be a prospectively filtered **single-domain antibody (nanobody/VHH/VNAR) + protein-antigen** subset; its eligible count is **UNKNOWN** until a frozen query is run. | **YES.** SAbDab2 provides full experimental structures and individual antibody instances, optionally with antigen chains, in mmCIF; antibody-antigen pairing and sequences are annotated. | **NO docking-decoy set supplied.** Alternate structures/conformations of an antibody may exist, but these are not a controlled same-target wrong-pose set. Physically plausible wrong poses must be generated independently and then screened score-blind. | **NOT SUPPLIED.** One external non-Dockground docking method must be selected and frozen prospectively; raw candidate poses and all rejections should be retained. | **FEASIBLE.** Stable SAbDab2 IDs, PDB IDs, antibody sequence/IMGT numbering and antigen pairing support screening. Family/domain homology must be computed on **both binder and antigen chains**; for paired heavy/light antibodies the binder family representation must include both chains. | Public search/bulk download. The official site states the data are available under **CC-BY 4.0**. | SAbDab historically annotates affinity where available, but a current systematic affinity-label count for the intended single-domain protein-antigen subset was **not verified**: **UNKNOWN**. Missing labels must not be imputed. | No supplied wrong poses; protein-antigen-only filtering is required; paired-chain antibodies may not match a single-chain binder input, making single-domain antibodies the simplest first subset; current eligible family-disjoint count is UNKNOWN; atom completeness and chain mapping still require per-entry checks. | **CONDITIONAL — highest-priority native binder source.** Not READY until family leakage, atom completeness and an independent wrong-pose procedure pass. |
| **CAPRI Scoreset v2022** — official dataset: https://scoreset.org/ ; CAPRI resources page: https://www.capri-docking.org/resources/ | **Generic protein-protein docking targets**, not a binder-design dataset. Native targets have published PDB structures; the benchmark exists to assess docking/scoring. | **YES in principle.** The official site describes models for CAPRI targets with published PDB structures. Candidate use still requires exact chain mapping, sequence identity checks and N/CA/C/O completeness on the chosen binder chain/design residues. | **YES.** The official v2022 site supplies both correct and incorrect docking solutions and CAPRI assessment quantities. | **YES — strongly independent of Dockground.** Decoys are an ensemble of models submitted by many CAPRI predictor/scorer groups rather than Dockground Set 2. The exact generation provenance can vary by target/model and must be retained. | **FEASIBLE but more laborious.** PDB/native mappings and decoy coordinates allow both-chain sequence/domain screening, but multi-interface/stoichiometric targets require careful chain normalization before homology checks. | Public browsing/download. An explicit dataset license was **not found on the inspected Scoreset/CAPRI pages**, therefore license is **UNKNOWN** for this audit and redistribution should not be assumed. | Systematic measured affinity/binding labels: **UNKNOWN / not established**. CAPRI quality labels are docking-quality annotations, not experimental affinity. | Generic PPIs; heterogenous decoy-generation provenance; many decoys may be physically poor for the intended matched-pose control; multi-chain/multi-interface mappings; license UNKNOWN; no binder-specific validation. | **CONDITIONAL — best inspected ready-made independent decoy source for mechanism confirmation, but not binder-specific confirmation.** |

## Official counts actually verified

### PINDER

The current official PINDER `2024-02` documentation reports:

- `PINDER-XL`: 1,955 PDB IDs / 1,955 clusters;
- `PINDER-S`: 250 PDB IDs / 250 clusters;
- validation: 1,958 cluster representatives;
- training: 1,560,682 bound dimer members from 42,220 clusters, with additional apo/AFDB pairings.

The 2024 primary paper abstract describes 2,319,564 dimeric PPI systems and up to 25 million augmented PPIs. These are PPI counts, **not counts of experimentally validated binders**. The count of records satisfying this project's binder-specific, both-chain family-disjoint and atom-complete requirements is **UNKNOWN**.

### SAbDab2

The official statistics page, last updated there on 11 September 2026, reports:

- 22,264 antibody structures;
- 11,604 PDB IDs;
- 6,897 SAbDab2 IDs;
- 19,913 structures with an antigen.

`19,913` includes the site's antigen categories and is **not** a verified count of single-domain antibody + protein-antigen complexes. The count that survives the project's protein-antigen, family/domain-disjoint, chain-mapping and complete-backbone gates is **UNKNOWN**.

### CAPRI Scoreset v2022

The official site reports:

- 96 targets;
- 148 interfaces;
- 170,310 decoys;
- 57.45 GB total size.

These are docking benchmark counts, not counts of experimentally validated binders. The number that would survive this project's family and physical-plausibility gates is **UNKNOWN**.

## Mandatory checks before any source can be used

The following procedure is score-blind and must be completed **before any model probability, loss, checkpoint, ranking or generated-sequence score is read**.

1. **Freeze source version and query.** Record source release/date, exact query/filter, identifiers, raw metadata checksum(s), and the intended binder/target chain definition. No backfill after exclusions unless a new cohort is explicitly versioned and frozen before scoring.
2. **Normalize chain mapping.** Map source chain IDs to target and binder roles; preserve original PDB/source chain IDs; verify sequence-to-coordinate correspondence; reject unresolved or ambiguous mappings. For antibodies, explicitly distinguish single-domain binders from paired heavy/light binders and preserve antigen-chain identity.
3. **Screen overlap against every protected project set.** Compare each candidate against: (a) all historical training records; (b) the original validation records; (c) the original final-holdout records; (d) every PR #6 cohort used for diagnosis/selection; and (e) all 26 frozen Dockground family components. This is an overlap audit only: do **not** score any protected validation/final-holdout example.
4. **Run family/domain homology on BOTH sides of the interaction.** Candidate target and candidate binder must each be screened against the corresponding chains in all protected/project sets. Use transitive family components rather than one-directional nearest-neighbor checks. Domain-level homology must be considered in addition to whole-chain sequence similarity so that a novel pairing of already-seen target/binder families is not mislabeled independent.
5. **Require coordinate compatibility.** Verify complete `N/CA/C/O` backbone coverage for every binder residue that could enter the frozen design mask, valid target coordinates required by the interaction graph, no sequence/structure indexing mismatch, and no silently repaired/mutated residues. Any failure is preserved; thresholds are not relaxed after inspection.
6. **Preserve native provenance and measured labels.** Native complexes must trace to an experimental PDB/SAbDab/CAPRI target record as applicable. Any affinity, KD/KA, neutralization, enrichment or other measured binding label is recorded only if explicitly sourced; otherwise the field is `UNKNOWN`. Missing experimental labels are never inferred from structure or docking quality.
7. **Construct/select wrong poses without model information.** For CAPRI, only source-supplied decoys with retained target/binder identity may be considered. For PINDER or SAbDab2, an independent non-Dockground docking method and its settings must be frozen **before** pose generation. Raw candidate poses must be retained so failed candidates are auditable.
8. **Apply physical plausibility gates to native and wrong poses.** At minimum verify chain identity, same intended binder/target sequences, backbone integrity, nontrivial interface contact, absence of gross steric clashes, absence of trivial dissociation, and a contact/interface burden that is not obviously incomparable to the native complex. Prefer reusing the repository's already-reviewed score-blind physical gates; if they are not portable to a new source, freeze any new thresholds before model scoring. Do not select the pose that gives a desirable model outcome.
9. **Freeze the independent manifest.** Write accepted and rejected IDs, rejection reasons, family-component IDs, source/structure hashes, native/wrong-pose provenance, measured-label availability, and physical-gate results. Only after this manifest is immutable should another agent receive the cohort for any model experiment.

## Source-specific pre-use checks

### PINDER

In addition to the mandatory checks above:

- treat `R/L` as dataset receptor/ligand labels, not proof of target/binder biology;
- require explicit evidence before calling a member an experimentally validated binder;
- do not treat apo or AFDB monomer coordinates as wrong target-binder poses;
- use the available UniProt/interface-cluster metadata as an initial screen, but re-run project-specific both-chain family/domain checks against all protected sets;
- require a newly frozen independent docking-decoy generation step if used for the successor's different-decoy-source confirmation.

### SAbDab2

In addition to the mandatory checks above:

- first prefer a frozen query for **single-domain antibody + protein antigen** complexes because it gives unambiguous binder semantics and minimizes paired-chain incompatibility;
- reject non-protein antigens for the first confirmation unless a separate task is predeclared;
- preserve SAbDab2 ID, PDB ID, antibody instance ID, antibody chain(s), antigen chain(s), experimental method and resolution metadata;
- cluster antibody binder sequence/domain and antigen sequence/domain independently; a novel antibody with a historically seen antigen family, or vice versa, is not automatically independent;
- require prospectively generated wrong poses from one frozen non-Dockground docking procedure and run the same physical gate on every candidate before any model experiment;
- record affinity/binding labels only when directly annotated/sourced; otherwise `UNKNOWN`.

### CAPRI Scoreset v2022

In addition to the mandatory checks above:

- preserve target ID, interface ID, PDB/native mapping, predictor/model provenance and CAPRI quality annotations;
- normalize stoichiometry and chain IDs before any family screen;
- exclude any target whose binder or target side collides with a protected project family/domain component;
- do not assume an `incorrect` CAPRI model is physically suitable: it must separately pass the project's clash/contact/backbone plausibility gate;
- do not choose decoys using the successor model. If multiple physically valid wrong poses remain, selection must use a deterministic score-blind rule frozen in the independent manifest;
- treat CAPRI docking-quality labels as geometry/reference annotations, not experimental binding-affinity labels.

## Fastest defensible independent confirmation

There are two distinct confirmation questions, and conflating them would overstate the evidence.

**Fastest independent decoy-source mechanism check:** use a small, family/domain-cleared subset of **CAPRI Scoreset v2022** because it already supplies a large decoy ensemble from a source independent of Dockground. Freeze chain mappings and a deterministic wrong-pose selection rule, apply the same score-blind physical gate, and hand only the frozen accepted manifest to the experiment agent. A positive result here would support only generalization to a different docking-decoy source on generic PPIs; it would **not** establish binder-design validity.

**Fastest binder-specific confirmation:** use a family/domain-cleared **SAbDab2 single-domain antibody + protein-antigen** subset as the native source. Generate alternative poses prospectively with one predeclared non-Dockground docking procedure, preserve all generated poses, and select physically plausible wrong poses using only frozen structural gates. This is slower than CAPRI because decoys must be generated, but it is the shortest inspected path to a result that actually has binder/target semantics. PINDER is useful as a large generic structural reserve or for metadata/family-screen tooling, but is not the preferred binder-specific confirmation source.

A defensible research sequence is therefore: **CAPRI first for unseen-decoy-source mechanism replication, SAbDab2 single-domain protein-antigen next for binder-specific replication.** Do not merge the claims. If CAPRI fails, preserve the failure and do not rescue it by selecting a different decoy after model scoring. If SAbDab2 cannot produce a family-disjoint, atom-complete, physically plausible wrong-pose cohort, report that data limitation rather than substituting generic PPIs as evidence of binder success.

## Current blockers

- No inspected binder-specific source supplies a ready-made, controlled same-target wrong-pose ensemble; SAbDab2 therefore requires independent pose generation.
- CAPRI supplies independent decoys but its targets are generic PPIs, not validated binder-design cases.
- PINDER is also a generic PPI resource and does not itself supply the needed wrong-pose intervention pairs.
- The exact number of candidates surviving **both-chain** project-wide family/domain exclusion is UNKNOWN for all three sources until the protected-set screening is run.
- The exact number with complete `N/CA/C/O` binder coverage at usable design positions is UNKNOWN until coordinates are checked.
- Current measured binding/affinity-label coverage for the intended SAbDab2 single-domain protein-antigen subset is UNKNOWN.
- Dataset redistribution/license terms for PINDER data and CAPRI Scoreset were not fully verified from the inspected source pages; do not assume rights beyond the clearly stated public access. SAbDab2 explicitly states CC-BY 4.0.

## Verdict

**No source is READY for model evaluation today without a new frozen independent manifest.**

- **SAbDab2: CONDITIONAL, preferred native binder source.** Best match to experimentally determined binder-target semantics; wrong poses and leakage/physical gates remain.
- **CAPRI Scoreset v2022: CONDITIONAL, preferred independent decoy source.** Ready-made non-Dockground decoys make it the fastest score-blind mechanism confirmation route, but it cannot by itself support a binder-design claim.
- **PINDER: CONDITIONAL for generic structural confirmation; NOT READY for binder-specific confirmation.** Strong metadata and scale, but generic PPIs and no supplied controlled wrong poses.

This report makes no novelty claim, no model-performance claim, no binding-success claim, and no clearance claim for any individual complex. Negative and UNKNOWN findings are intentional and must be preserved.
