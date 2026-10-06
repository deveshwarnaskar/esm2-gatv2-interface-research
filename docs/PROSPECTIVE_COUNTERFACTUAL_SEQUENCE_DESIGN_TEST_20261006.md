# Prospective counterfactual interface sequence-design decision test — 6 October 2026

**Status:** protocol candidate for a new independent cohort. No data have passed it, no successor is trained, no novelty claim is made. The external data engine must reconcile this with its independently frozen source/pose protocol *before any model scores*, retaining versioned differences rather than silently changing gates.

## Task, causal contrast and limits

Input for a single example: target amino-acid sequence and experimental target structure, one candidate binder backbone, the binder's fixed-context residues, a frozen set of designable binder positions, and an intended target-binder relative pose. Output: normalized 20-AA probabilities per designable binder position and sampled binder sequences.

The controlled intervention changes only relative target-binder pose G while holding target identity/coordinates internally, binder identity/backbone, fixed context, design masks and model random seeds/decoding order constant. Record native G+, source supplied alternate G-, and a no-contact G0 separately. If the source decoy changes binder backbone or chain sequence, map corresponding residues and align on binder N/CA/C/O; exclude rather than falsely call it a pose-only contrast when the backbone cannot be held fixed. Random target-identity shuffle is a *different* intervention. A CAPRI wrong pose is a docking-quality negative, **not an experimental nonbinding label**.

## Score-blind eligibility and split protection

1. Freeze source release, query, retrieved bytes/hashes, publication chronology, chain maps, candidate queue, all reject reasons and split assignment before inspecting new-model/baseline scores. The [pinned CAPRI ten-target metadata queue](../02_data/capri_binder_candidate_queue_20261006.json) is *uncleared*; T096/T097 share eGFP, T123/T124 share PorM, T124 has anomalous metadata, and some artificial entries are self-assemblies. Acquire SAbDab2 or another binder-specific source for more independent families.
2. Exclusion graph over **both chains**: exact UniProt/PDB aliases, whole-chain sequence homology, local domains and structural/interface similarity, plus publication/benchmark leakage checks against historical training, PR #5/#6, the 26 frozen Dockground components, the historically exposed validation IDs and final holdout IDs. Transitive components stay in one split. The historical validation/final records are **exclusion anchors only**; do not score them to select a method. Report thresholds, tools and every rejection.
3. Prespecify target/binder atom completeness, mapping coverage, geometry and clash criteria before scoring. For each prospective pose pair, report *per frozen design position* presence and count of target contacts at a declared heavy-atom and CA distance cutoff, ratio/distribution of native-versus-decoy contact burden, the identity of contacted target residues, interface area/shape, interface RMSD and source docking-quality label. Distinguish no-contact dissociation, contact-retaining wrong pose, and near-native pose; never pool them as equivalent negatives. Archive all source candidates. The old V0 cannot be repaired by selecting 27/447 balanced positions post hoc.
4. Keep a source/family separated confirmation cohort inaccessible for fitting, threshold selection and architecture choice. Declare which development observations are already exposed.

## Matched methods and endpoints

Run on identical examples and frozen positions, with identical fixed-target visibility and decoding orders when feasible:

- official full-backbone ProteinMPNN binder-only P0 and full-complex P1, ordinary complex logits and positive/negative state-logit combinations;
- official LigandMPNN complex design when published weights/inputs support the comparison; record exact protein-sidechain information available;
- frozen ESM-2 8M and PST 8M as sequence/intrachain-information controls, clearly separated from complex inverse folding;
- geometry/contact count and docking quality scores as nonsequence pose explanations;
- feasible released target-aware baselines, especially RedNet/AntiFold or Odin-like interface-masked negative-state sequence optimization, with input/compute mismatches declared; no improvised clone presented as reproduction;
- if a new mechanism is eventually considered, ablate binder-only, target-sequence-only, target geometry, interface geometry, residue-level control and pose-specific training one at a time.

Primary predictive quantities: full 20-way distributions; per-position cross-entropy and native-residue log odds relative to P0; calibration/error by contact burden; pose response at *retained-contact positions*; family-level effect sizes and cluster-bootstrap confidence intervals. For design, sample equal numbers of sequences at matched temperature/computation, then independently assess fold recovery, target-pose confidence, off-target/alternate-pose confidence, interface clashes/shape and diversity. An AF-based metric is a proxy, not binding success. Experimental affinity/selectivity is a later, separately budgeted claim.

**Decisive positive:** an architecture specified after the baseline gate improves both sequence design and pose-specific selectivity on truly unseen binder and antigen families versus the strongest same-information baseline, with interval excluding a practically negligible effect, and mechanism ablations attributing the gain to a previously unclaimed component. An exact-method prior-art audit of that component is mandatory *before* training it.

**Negative or indeterminate:** absent eligible contact-retaining wrong poses, too few independent families, contamination, baseline equivalence, point-estimate-only gain, failure of target/pose shuffles, or native NLL gain without sequence-level utility. Publish all of these as results. A novelty claim is **none** in every such case.

## Decision for the next 24 hours

By the user-requested checkpoint around **7 October 2026 20:06 Asia/Kolkata**, report whether independent family mapping, source decoy acquisition, physical/contact gates and at least one serious matched baseline are actually complete. If not, give exact counts and the limiting step. This is a reporting milestone, **not a promise** of a novel architecture or validated binder.

The broad P0 + target correction and residue-level negative-interface objectives already collide with ProteinMPNN multistate design, Refold, RedNet, ResiDPO and Odin-Multi; see the [capability matrix](TARGET_CONDITIONED_SEQUENCE_DESIGN_CAPABILITY_AUDIT_20261004.md) and [Odin full-method audit](ODIN_MULTISTATE_EXACT_COLLISION_20261006.md). The only remaining candidate question is an empirical, same-target *contact-retaining competing-pose sequence distribution* gap, subject to this protocol and another collision audit.
