# V6 assay family and eligibility gate — 2026-10-07

**Status: `V6_PAIRED_GATE_FAIL`. Score-blind family/assay eligibility only; no model output or per-case assay value was used to choose cases. Novelty claim: NONE.**

This checkpoint executes the eligibility rules frozen in `docs/V6_ASSAY_SOURCE_FREEZE_20261007.md`. It preserves the V5 negative pose result and does not reopen docking, CIGAT, PR #5/#6 selection, the exposed validation split, or the original final holdout.

## Frozen candidate inventory

The machine-readable inventory contains **24 measured-assay candidate records** from the sources whose structures and source metadata could be mapped without consulting model performance:

- AbDesign: 14 antibody–antigen complexes from the pinned 658-row selected ELISA cohort.
- Hsu/AbBiBench paired screens: CR9114 H1/H3 and CR6261 H1/H9, the only two pinned same-sequence paired binder systems verified from those normalized tables.
- AB-Bind: three metadata-paired antibody systems (bH1 VEGF/HER2, CR1 BoNT/A1/A2, E2 MT-SP1/Epithin), totaling 51 shared single-mutation keys before family certification.
- AbAgym: five antibody-mutated DMS records; two are the same G6 binder against Ang2 and VEGF, giving at most four named binders before family screening.
- Anthropic is excluded from the per-residue mutation inventory because the independently frozen V3 shared-root audit found zero <=3-AA sequence pairs; its whole-design wet-lab data remain a different endpoint.
- de Kanter is not counted because the current preprint does not provide the raw measurement table required for a reproducible frozen assay analysis.

`candidate_inventory.json` SHA256:
`8295ee8efcbe9fb60ebf4a49fc10b2692fc1adcafa30d485408ff128b22d874b`.

## Both-chain/domain protected-family screen

The screen reuses the previously frozen local BLOSUM62 family rule:

- gap open `-10`, extension `-0.5`;
- whole-chain family: >=30% identity and >=80% coverage of both sequences;
- embedded-domain family: >=40% identity, >=40 aligned residues, >=80% shorter-sequence coverage and >=40% longer-sequence coverage;
- length-ratio prefilter `0.40`.

Protected anchors include historical project train/validation/final identifiers, PR #5/#6/post-release sources, the Pierce/DeepRank V2 source population, and V4/V5 external-binder sources. The screen uses both binder and target chains/domains. Direct PDB identity is also an exclusion.

Counts from the frozen screen:

- candidate records: **24**
- protected anchor sequences: **3,875**
- protected anchor PDB IDs: **2,047**
- candidate–anchor checks: **127,875**
- local sequence alignments run: **91,883**
- anchor-clean records: **0**
- anchor-tainted records: **24**
- clean transitive family components: **0**
- paired metadata candidate records: **5**
- paired anchor-clean records/components: **0 / 0**
- AbDesign anchor-clean records/components: **0 / 0**

All 24 candidates are therefore overlap/lineage diagnostics only under the frozen protection rule. This does **not** mean their experiments are invalid; it means they cannot serve as new independent family evidence for this project.

The full record-level screen, including every direct-ID and sequence/domain hit, is preserved as `family_screen.json`, SHA256:
`0a96fedadf2dc213317c370933bbd4d72a103b7aa9ccbc2c5c024ad6861372d9`.

## Paired-data decision

The predeclared gate required at least **five clean, independent, fixed-backbone, quality-controlled binder-mutant x target-condition systems**, with at least three independent confirmation components. The observed count is **zero** after the protected-family screen.

Independent reasons also prevent certification before the family screen:

1. de Kanter raw labels are unavailable at the current preprint stage.
2. AbAgym is not a paired binder-mutant x target matrix.
3. AbDesign is single-target per complex.
4. Hsu/AbBiBench contributes only two same-sequence paired systems and the pinned normalized tables do not provide a matched per-variant quality observable.
5. Anthropic shared-root variants failed the preregistered small-mutation gate.
6. AB-Bind contributes only three metadata-paired systems; quality control is unmeasured, two second contexts are homology-model structures, and bH1 is directly collided by the historical ADAPT target-specific design study.

Therefore the measured paired route is a **NO-GO for architecture training or family-generalization claims** under V6. The criteria are not relaxed.

## AB-Bind descriptive diagnostic discovered after the freeze

The parallel audit subsequently completed the preregistered official full-backbone ProteinMPNN descriptive diagnostic for all 51 AB-Bind paired mutations (Actions run `37529971401`, successful after a dependency-only rerun; artifact digest `sha256:402aee5ac23c3167c266662c7aeec5cc3c17d1be9d09b38249f32878bebdba37`). These values were **not used in this family selection**.

Its three-system result is descriptive only: bH1 shows modest complex-context correlation with the measured target contrast but is historically ADAPT-selected; CR1 has nine paired mutations and broad bootstrap uncertainty; E2 has eight paired mutations and no useful positive complex-context correlation. The panel has only three systems, no measured protein-quality control, and all three are protected-family tainted here. It therefore cannot rescue the failed V6 family gate or justify IQDI training.

## Consequence and fallback

The frozen paired target-allele interaction route stops here. The next allowed route is a separately frozen **measured single-target sequence-design benchmark**, with its claim reduced accordingly. It must not reuse the tainted antibody systems as independent confirmation. Whole-design Anthropic measurements may be used only as a measured design-outcome/challenge endpoint because sequence, backbone and pose can co-vary; they cannot be relabeled as fixed-backbone per-residue supervision.

Before any new model training, the exact-mechanism collision verdict must also be closed. ADAPT, ProteinMPNN multistate design, Hsu, Janusz, Refold, AgForce, ConTact, Odin-Multi, RedNet, AlphaBind, Proteina-Complexa, ALLM-Ab and related work already occupy broad target-conditioned, target-specific residue-utility, affinity-guided and multistate claims.

### Decision log

**FACTS:** 24 source-mapped assay candidates; 24/24 protected-family tainted; 0 clean components; paired gate minimum 5, observed 0. V5 remains 0/270 eligible competing poses.

**FAILURES:** no independent multi-family paired target-condition mutation cohort survived the frozen V6 source/family rules.

**HYPOTHESIS:** target geometry may still improve measured single-target mutation ranking or whole-design outcome on an independently eligible source, but that is a narrower question and must beat matched baselines.

**NOVELTY CLAIMS:** NONE.
