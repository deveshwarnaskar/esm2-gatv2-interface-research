# V6 measured-assay source and eligibility freeze — 2026-10-07

**Status: frozen before any V6 per-case model-performance comparison. Novelty claim: NONE.**

This checkpoint replaces the failed V5 wrong-pose route with measured binder-sequence evidence. V5 remains a preserved negative (0/270 eligible LightDock poses in 0/9 independent families); no V5 threshold is changed and no no-contact pose is relabeled as a plausible wrong pose. PR #5, PR #6, the original exposed validation set and the original final holdout remain outside V6 model selection.

Eligibility decisions below use source metadata, assay schema, sequence/structure identifiers and public methods only. No V6 model score has been used to choose a source, family, mutation or target. One AbDesign example row was viewed while verifying the published CSV schema, but case-level experimental values are not used for source/family selection.

## Frozen sources

### de Kanter et al. 2026 four-VHH study

Pinned public preprint: `10.64898/2026.03.24.713863v1`; locally captured full HTML SHA256 `8d024b96780c64e18947f345980c3f7a9dd6aa15aea8658ea6b6f02cf08c768f`.

The manuscript measures mutations in both antigen and VHH and uses control VHHs to separate protein-quality from interaction effects. It also evaluates ProteinMPNN, AbMPNN, ESM-IF1, AntiFold, ESM-2 and other structure/sequence baselines. However its current Data Availability statement says all data underlying figures will be released only upon manuscript approval, and the code statement says the same. Therefore **raw measurement access is currently unavailable** and this source cannot supply a reproducible V6 training/evaluation matrix now. Figures are not reconstructed into labels.

### AbAgym

Pinned upstream `3BioCompBio/Abagym@87af82ad68bb90921e15fb8b79c7bcb1d05b23d3`; `AbAgym_metadata.csv` Git blob from the prior score-blind audit is `b9e1a532b031c6ff89a961a1926fa8ec36e6877e`; downloaded file SHA256 `43e31a096414f09c2c2c7e06104138cc2e0a337e91544ed4e2a43c8a37effc90`; README SHA256 `003e64a74651a0a00daf373140317e30d77e9ea9a54c8ee913d8dd99150d739a`.

Metadata has 68 DMS records: 63 mutate antigen and only five mutate antibody. The antibody-mutated records are G6/Ang2, G6/VEGF, Cetuximab/EGFR, D441/lysozyme and trastuzumab/HER2; G6 is shared, so there are at most four named binder systems before homology/protected-set screening. `DMS_score` is assay-dependent and is **not** treated as direct Kd supervision. Source use is noncommercial-only. Antigen-mutant rows are not converted into binder-substitution labels.

### AbDesignDB

Pinned public Google Drive folder `1vF568s3Ge-fCQ-8-oAJIEH3BLr3O3k6H`, downloaded 2026-10-07. Current archive hashes: `abdesign.tar.gz` `988ef0c28b92efe5c36fa620cb4aa48164bf3d1c78c5752e4159709dba468e32`; `datasets_mut.csv` `a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e`; `datasets_wt.csv` `cad4d7843722f63d911c4fff525c0c3b062c24455577497b8f6ddfcc10de3c51`; `datasets_wt.xlsx` `16baa65036ae88fea85c4d89b0050edb756627499282b136e4a7d0a0c8b3585b`; `README.md` `49d5fc11bdd078f5430c3aa60259042053f31a8e7530c2b5ec4e849dd0b558be`; license `3711f963c05d0be80d53e5923308a6dee31b203da23435c9cfb7c7b6e4dd5e19` (CC BY-NC 4.0).

The downloaded current table reconciles the current website/Janusz cohort: 658 AbDesign rows, 14 complexes, all ELISA with `elisa_mut_to_wt_ratio`, all antibody heavy-chain mutations. The 14 PDBs are `1BJ1,1BVK,2YSS,5F9W,5GGS,5GGV,6MFP,6NMS,6NMU,6RP8,6XKR,7BEJ,7JMO,7KF0`. The original paper's 672 count is a different reporting/inclusion state and is not silently substituted for this pinned 658-row archive. AbDesign is a single-target mutation source per complex, not a paired binder-mutant × target-allele matrix.

### AbBiBench / Hsu experimental landscapes

Pinned code `MSBMI-SAFE/AbBiBench@7d9c73e23c3c535fbb73ef073cf2fb9633e1fda8`; code README SHA256 `e69faba4f834320662e247059b352b92d272e9f49c0f1b010aef827580eb80fa`. Pinned public dataset `AbBibench/Antibody_Binding_Benchmark_Dataset@556fd6913aa231c0d342a8658818be8f963fd582`; metadata SHA256 `32d95c51193b496dd7c747820d008a628a19f7fe85f912dfc2eedb51bbda20e9`; dataset README SHA256 `0d036ce99cd8f532a28b0d7828697f7caafc093eadfc3a07334c3021e7914c22`; license CC BY 4.0.

The Hsu-associated paired landscapes are retained as explicit paired-assay candidates, not multiplied into families by row count. Exact sequence-set checks on the pinned CSVs show CR9114 H1/H3 has 65,093 exact antibody sequences measured in both conditions (65,094 H1 unique; 65,535 H3 unique), while CR6261 H1/H9 has 1,812 exact sequences in both (1,887 H1; 1,842 H9). These are **two binder systems**, not four independent families. G6 Ang2 and G6 VEGF have zero exact sequence-pair overlap in the pinned AbBiBench files and therefore are not counted as a same-variant paired-target matrix. Alternate-antigen structure provenance must be labeled separately from the experimental assay endpoint.

### Anthropic two-vendor miniprotein release

Pinned Hugging Face dataset revision `9e1b81696da46835e9e9cde9a3da976e0abc92ab`; official docs/tables archive SHA256 `bb7d45f9957bee70e715191566577d59e69363e42f18981aa96468b4b6547dec`; shipped manifest SHA256 `29e44b064352ad4c1bf3903028840a0b108ed711faae79513dc42cf0f0223020`; license file SHA256 `2e3fbdf3eeb6d70141dd55edb936f29eb916689661f04efae45ab56965cd924c` (CC BY 4.0).

The release has 1,440 unique design sequences against 16 design targets; mature GDF-8 wet-lab results are explicitly inconclusive/excluded, leaving the reported 1,320 interpretable assayed designs over 15 targets. Adaptyv and Twist use materially different ligand formats; Twist is bivalent Fc-capture, while Adaptyv uses monovalent design immobilization. Oligomeric analytes, vendor-specific antigen forms, fit bounds, capture/expression and avidity flags must remain explicit. Claude's final assessment is a rubric, not a new measurement; raw vendor fields or a preregistered vendor consensus are preferred.

Score-blind provenance inspection found 894 root-backbone IDs among 1,440 designs; 444 root-backbone groups contain at least two distinct sequences (maximum eight), but **every multi-design root group belongs to one design target only**. Twist metadata has three analytes per measured design. Ortholog panels exist for EGFR, IL-7Ra, PD-L1, TNFa, TREM2 and TrkA (human/mouse/cyno) and for VEGF-A/15-PGDH (human/mouse). Thus same-design cross-ortholog measurements exist, but the shipped design/co-fold geometry is for the design target and does not by itself establish an experimentally resolved ortholog complex. Design models are heterogeneous (all-atom, backbone, threaded backbone, CA trace or absent), and sequence and final design geometry can co-vary.

A parallel audit had already frozen this source *before* outcome inspection (`docs/ANTHROPIC_BINDER_V3_METADATA_ENDPOINT_FREEZE_20261007.md`, freeze commit `24bffb1876022eea1c77d023112904fdc1ed970b`) and is authoritative. Its successful score-blind metadata Action run `37526633789` verified 1,254 Twist-measured designs, 719 human+mouse same-design assays (599 also cyno), and 444 shared-first-ancestor multi-sequence groups. A predetermined one-pair-per-target coordinate audit (corrected run `37527347139`) passed 8/15 targets under fixed geometry thresholds, but each pair changed 13–30 amino acids. The separately frozen raw-vendor assay screen `37527765612` then found **0/8** strict both-bind versus neither-bind contrasts. Finally, exhaustive shared-root inventory run `37528011097` found 719 equal-length sequence pairs and four unequal-length pairs across 413 interpretable target groups, with **zero 1-AA, zero 2-AA and zero <=3-AA pairs**. Thirty-three strict vendor outcome contrasts exist, but all change >3 residues and their backbone/pose comparability is unverified. Therefore Anthropic V3 is **NO-GO for per-residue measured mutation utility from shared-root variants**; it remains useful only for ortholog specificity/descriptive whole-sequence design questions under separate claims.

## Frozen V6 eligibility protocol

### Primary paired-interaction gate

A `paired_system` is one parent binder/backbone family for which the **same binder sequence variants** are measured against at least two target alleles/orthologs/off-targets in a compatible assay. Rows are never independent systems.

A paired system is eligible only if all of the following hold before model scoring:

1. Binder variants map exactly to the same parent binder residue numbering and design mask. The intended sequence variable is known; antigen-mutant-only datasets cannot substitute.
2. Binder structural input is fixed across variants: use one parent experimental backbone, or a source-defined common root backbone whose N/CA/C/O coordinates are reproduced within 0.5 A CA RMSD after rigid alignment. Variant-specific optimized backbones do not qualify as fixed-backbone supervision merely because they share ancestry.
3. At least two target conditions have actual measurements for the same variant identities. Assay platform, score direction and censor semantics must be compatible within the contrast; missing target measurements are not negatives.
4. A target-independent quality observable exists (expression, stability, matched control binder/target, or source-defined quality/capture measure) for the same variant, or the system is flagged `NO_PRIMARY_QUALITY_CONTROL` and cannot train the claimed quality-disentangled interaction objective.
5. Direct affinity is preferred. Bounds are retained as censored observations rather than clipped point values. ELISA/enrichment/DMS scores remain source-specific monotonic outcomes and are never renamed Kd.
6. Target allele/ortholog structure status is explicit: experimental, source-modeled, externally modeled, or `sequence_only`. Reusing wild-type/human side-chain coordinates for a changed target is an approximation control, not experimental geometry.
7. Binder and target chains pass the unchanged protected both-chain/domain family screen against historical training, PR #5/#6, exposed validation/final anchors, Pierce/DeepRank and V4/V5 sources. The original exposed validation/final holdout remain exclusion anchors only.

The paired-interaction route requires **at least five clean independent binder-family components** after transitive family screening, with at least three reserved for frozen confirmation. If 5–7 clean components survive they may support paired external evaluation but are insufficient by themselves for a 3-train/2-development/3-confirmation interaction-model split. A fully self-contained paired training/development/confirmation experiment requires at least eight clean components. Family assignment is deterministic from frozen family hashes, never assay/model performance.

### Single-target fallback gate

If fewer than five clean paired systems survive, record `V6_PAIRED_GATE_FAIL` and do not weaken the paired criteria. The fallback benchmark may use measured single-target antibody mutations (AbDesign/AbBiBench/eligible AbAgym) with a reduced claim: target-conditioned sequence-model behavior on measured mutation decisions, **not** quality-disentangled cross-target interaction learning. It still requires exact sequence/structure mapping, source-specific endpoint direction/censoring, both-chain/domain family separation, identical design positions across baselines and no original final-holdout selection.

### Anthropic-specific pre-model gate

Anthropic may enter the paired route only through groups frozen from provenance before outcome inspection. Candidate groups must share `prov_root_backbone_id`, contain >=2 assayed sequence variants, and have the same Twist ortholog panel. A narrow structural slice may then be inspected. All candidate binders must satisfy the 0.5 A common-backbone criterion; no group is chosen based on binding. The ortholog target structure must be provenance-labeled. Groups failing fixed-backbone geometry remain an external measured design-outcome challenge, not per-residue mutation supervision.

## Decision boundary

This freeze authorizes source/family eligibility analysis and matched baseline preparation only. It does **not** authorize IQDI or another successor as novel. No new trainable 20-AA model is implemented until: (a) the paired or explicit fallback assay gate is frozen and passed for its stated claim, (b) exact-mechanism collision audit is complete, and (c) official matched baselines are reproducible on identical examples/masks.

**FACTS:** source revisions/hashes and assay semantics above; V5 remains 0/270; no V6 model score used.

**FAILURES:** de Kanter raw data unavailable at current preprint; AbAgym alone has <=4 named binder systems; AbDesign is single-target; currently verified AbBiBench paired landscapes provide two same-variant binder systems; Anthropic's already-frozen shared-root screen is NO-GO for per-residue mutation utility (no <=3-AA pairs, and 0/8 strict contrasts in the predetermined geometry-passing first-pair cohort).

**HYPOTHESES:** no currently verified source reaches the five-family paired mutation gate. V6 should test protected-family eligibility of the two Hsu paired systems and then execute the preregistered measured single-target fallback unless a new independently frozen source supplies additional paired systems.

**NOVELTY CLAIMS:** NONE.
