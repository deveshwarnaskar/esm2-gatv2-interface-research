# Prospective CAPRI T050 pose gate — 2026-10-06

Status: **thresholds frozen before archive-wide pose metrics and before any sequence-model/baseline score.** This protocol is a score-blind physical eligibility test, not evidence for binding or novelty.

## Frozen inputs

- Only family-clean binder-specific CAPRI lead: `T050 / 3R2X`, target chains `A+B`, designed binder chain `C`.
- Native T050 PDB SHA256: `74879451106f045653f4824c297460ae493385282a2aa37803412fb5cc1083b7`; native parsed standard residues are A=322, B=171, C=82 and every residue has N/CA/C/O.
- Official predictor archive `P-T050.1.pdb.gz`: 27,578,352 bytes, SHA256 `c158b2cf09628c8189f09398366e4f8663cd1797c5efc08d4b629666992f980f`.
- Official predictor CSV `P-T050.1.csv`: 75,833 bytes, SHA256 `7b5f75e246433f1b7bbddb55177b14ba4595fb085a8f45e325ec9d572814a160`.
- Source model order is the CAPRI `MODEL` serial order. CAPRI classification/DockQ is recorded for interpretation but is **not** used to select a pose.

The already inspected first source model changes chain lengths (A326/B172/C90 versus native A322/B171/C82), so direct source coordinates are not assumed to be a fixed-backbone intervention. The gate therefore tests a **source-derived rigid pose transform**: source target chains are aligned to the native target, then the source binder orientation is fit by a rigid transform and that transform is applied to the *unchanged native binder coordinates*. The resulting G- keeps native target coordinates, native binder sequence/backbone, atom set and design positions fixed; only relative pose changes. It must be labeled derived, not an untouched CAPRI decoy.

## Mapping and transform eligibility

Sequence correspondence uses one deterministic global BLOSUM62 alignment per same-named chain, gap open `-10`, extension `-0.5`. For each model:

- target chain A and target chain B each require >=90% native-sequence mapped coverage and >=85% identity over mapped residues;
- binder chain C requires >=95% native mapped coverage and >=85% identity;
- target rigid fit uses identical mapped C-alpha residues from A+B and must have RMSD <=3.0 A;
- binder rigid fit uses N/CA/C/O atoms from identical mapped binder residues after the target alignment and must have RMSD <=2.5 A.

Any mapping or atom-completeness failure rejects that source model. No chain swapping, residue renaming or manual rescue is allowed.

## Frozen design positions and physical gates

Design positions are defined **once from the native structure only**, before looking at source-model likelihoods: native binder residues having both (a) at least one target C-alpha within 8.0 A and (b) at least one target heavy atom within 5.0 A. The same residue indices are used for every candidate G- and later every baseline.

A source-derived pose is eligible only if all of the following pass:

1. **C-alpha target-contact retention:** 100% of frozen design positions retain >=1 target C-alpha within 8.0 A.
2. **C-alpha interface burden:** total target-binder C-alpha edge count at 8.0 A is between 0.5x and 2.0x the native count.
3. **Heavy-atom contact retention:** >=80% of frozen design positions retain >=1 target heavy-atom contact within 5.0 A.
4. **Heavy interface burden:** target-binder residue-pair contacts within 5.0 A are between 0.5x and 2.0x the native count.
5. **No severe clash:** zero target-binder heavy-atom pairs closer than 2.2 A.
6. **Competing-pose distinctness:** binder C-alpha RMSD relative to native in the fixed target frame is >=4.0 A, and target C-alpha contact sets change at >=50% of frozen design positions.

The thresholds are not relaxed if no model passes. Every rejection and every passing model is preserved. The **primary G-** is the lowest CAPRI model serial satisfying all gates. This tie-break cannot optimize a sequence-model score or a physical metric after thresholding.

## Null control

G0 is not a competing pose. It is generated from the native complex by translating the unchanged native binder 50 A along the native target-centroid -> binder-centroid unit vector. It must verify zero 8 A C-alpha target edges at the frozen design positions. G0 is reported as a dissociation/no-contact control only.

## Decision boundary

If no source-derived T050 pose passes, CAPRI T050 fails Gate B and no baseline pose-specific claim is run from it. If one passes, it authorizes only a **single-family feasibility baseline probe**; it is not an independently confirmed binder cohort and cannot support family-level generalization or novelty by itself. Original validation/final holdouts remain exclusion-only and unscored.
