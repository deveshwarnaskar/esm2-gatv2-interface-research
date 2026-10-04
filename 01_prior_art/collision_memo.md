# Exact-mechanism collision memo — 2026-10-04

Status: **bounded literature audit; candidate mechanism survives only provisionally. This is not a novelty claim.**

## Mechanism audited

The successor is evaluated as a conjunction of requirements, not as a bag of familiar components:

1. A strict binder-only inverse-folding distribution `P0_i(a)` that receives binder backbone/fixed binder context and **no target information**.
2. A separate target/interface branch that produces an explicit, centered 20-amino-acid logit correction `delta_z_i(G)` rather than an unrestricted hidden-state rewrite.
3. `PG_i = softmax(z0_i + delta_z_i(G))`, with exact-zero residual when no target-interface edges exist and constrained behavior away from the interface.
4. Matched interventions on the **same target, same binder backbone, same binder sequence labels/context, and same design mask**: `G+` native/near-native versus a physically credible wrong relative pose `G-`.
5. Residue-level realized marginal target contribution `U_i(G) = log PG_i(y_i) - log P0_i(y_i)`, trained/evaluated so that `U_i(G+) > U_i(G-)` on interface positions.
6. A target-identity shuffle/ablation at fixed geometry to test whether target chemistry, rather than anonymous contact density, drives the correction.
7. At inference, only one candidate pose is required; wrong poses are training/evaluation interventions, not a second inference input.

The audit therefore asks whether prior work already implements this **full identifiable decomposition plus matched physical-pose supervision**, not whether it uses a PLM, GNN, inverse folding, contrastive loss, or target conditioning.

## Strong collisions that narrow the claim

**Target-conditioned inverse folding is already established.** ProteinMPNN can be applied to complexes, and PeptideMPNN explicitly finetunes ProteinMPNN for peptide sequence generation conditioned on a fixed target binding site. PeptideMPNN also prioritizes target-contacting peptide residues in the decoding order. LigandMPNN establishes atomic-context-conditioned sequence design. Therefore neither “the target changes binder amino-acid probabilities” nor “interface-aware inverse folding” is claimable.

**Structural adaptation of protein language models is already established.** LM-Design, PST, SPURS, EvoStruct, SurfDesign and RIGA-Fold cover multiple forms of structure/PLM fusion, frozen-backbone structural modules, geometric adapters, surface encoders and gating. This closes the old CIGAT route: changing GATv2 to another geometric operator, changing an insertion layer, or adding a generic gate is not a defensible novelty axis.

**Output-logit contextualization and contrast are already established.** LOGICA performs context-conditioned learning in the native output-logit space using gated cross-modal adapters and contextualized token likelihoods. Thus “explicit logit-space context” or “contrastive likelihoods” alone are not claimable.

**Contrastive binder design/selectivity is already established.** RedNet encodes target interface side-chain information and uses contrastive decoding to balance affinity/stability and discriminate on-target from structurally similar off-targets. Odin-Multi jointly optimizes one binder sequence against multiple on/off-target complexes; its methods include LigandMPNN/ProteinMPNN-derived sequence-distribution objectives. Therefore “positive versus negative interaction context” and “contrastive binder sequence design” are not claimable by themselves.

**Binder-alone and complex objectives can already coexist.** Mosaic exposes binder-target and binder-alone feature/objective construction in a composite design framework. Refold separately establishes learned utility/trust gating for structural priors. The successor cannot claim novelty for simply subtracting a monomer score, combining monomer and complex losses, or adding a learned trust scalar.

**Broad target-conditioned binder generation is rapidly crowded.** Proteina-Complexa and other 2026 binder systems make target-conditioned generation and sequence/structure co-design a mature capability. The candidate must remain a narrow sequence-design mechanism claim rather than a general binder-generation claim.

## Closest unresolved collision

The most dangerous combination is not one paper but the union of several:

- PeptideMPNN: fixed-target, interface-aware inverse folding;
- LOGICA: context-conditioned native token logits and log-likelihood contrast;
- RedNet: target-aware binder inverse folding plus contrastive sequence decoding;
- Odin-Multi/Mosaic: target-complex sequence-distribution objectives and binder-alone/complex composite objectives;
- Refold: learned utility gating.

The bounded review did **not** find a primary source that simultaneously (a) defines a strict target-free binder distribution `P0`, (b) learns an explicit amino-acid logit residual on top of that distribution, (c) holds target identity, binder backbone, binder sequence context and mask fixed while only the relative target-binder pose changes, and (d) supervises the residue-level marginal contribution against physically credible matched wrong poses.

That absence is not proof of novelty. In particular, implementation details in new 2026 systems, unpublished work, patents, or inaccessible supplements may still collide. The claim remains provisional until the experimental baseline gate is passed.

## Updated claim boundary

Do **not** claim any of the following individually: target-conditioned inverse folding; target chemistry at the interface; target-contact-first decoding; binder-versus-complex objectives; output-logit contextualization; contrastive likelihoods; on-target/off-target contrastive decoding; utility/trust gating; PLM plus structure; GATv2/geometric attention/equivariant message passing; or native-sequence recovery improvements.

The only remaining candidate mechanism is the conjunction:

> **An identifiable target-interface amino-acid logit residual over a strict binder-only inverse-folding distribution, learned and tested through same-complex matched physical pose interventions so that the correct pose contributes more residue-specific native-sequence information than a credible wrong pose.**

Even this wording must remain “candidate contribution” until the matched baseline and physical-pose experiments below succeed.

## Required empirical kill test before claim freeze

Run strong established inverse-folding systems on identical residue masks and the same binder backbone under:

- `A`: strict binder-only structure/context;
- `B`: the same binder plus target in native/accepted near-native pose `G+`;
- `C`: the same binder plus the **same target structure** in a physically credible wrong pose `G-`.

For each residue, measure `Delta+ = log p(y|B,T,G+) - log p(y|B)` and `Delta- = log p(y|B,T,G-) - log p(y|B)`. The candidate is weakened or rejected if ProteinMPNN/PeptideMPNN/RedNet-like established systems already show a robust positive `Delta+ - Delta-` across prospectively separated families under the same physical controls.

No architecture training should be scaled before that result. The original PR #5 validation/final holdout is not part of this pilot and remains sealed.

## Decision at this checkpoint

**Literature gate: PROVISIONAL PASS, not novelty.** No exact full-mechanism collision was found in this bounded 2026-10-04 review, but several high-adjacency methods sharply constrain the language and make the matched baseline experiment mandatory.

**Training gate: CLOSED.** There is not yet evidence that the proposed residual learns a capability absent from strong existing inverse-folding systems under matched physical pose interventions.

**Next action:** review and integrate the bounded ProteinMPNN intervention harness only after validating that the intervention changes relative pose rather than internal target conformation, rerun focused/full software tests, then freeze a physically credible paired-pose pilot cohort. Do not fall back to synthetic rigid transforms that previously failed plausibility/coverage gates.

See `capability_matrix.csv` and `source_ledger.json` for the auditable source-by-source record.

## Matched CA-ProteinMPNN pilot update — 2026-10-04

The first prospective eight-complex Dockground A/B/C pilot is now frozen under GitHub Actions run `37224644116`. Official CA-ProteinMPNN did **not** meet the predeclared baseline-collision gate: across-complex mean `Delta_pose = -0.218441`, deterministic complex-bootstrap 95% interval `[-0.440068, -0.043551]`, with 2/8 complex means positive. This means the pilot did not establish that this CA-ProteinMPNN configuration already assigns greater native-residue sequence contribution to the near-native pose than to the matched wrong pose.

This is not a novelty pass. A post-run physical audit found an asymmetry in raw all-heavy-atom preparation: all eight Dockground near-native G+ poses have sub-1.5 Å heavy-atom contacts, whereas G- selection imposed a >=1.5 Å threshold. CA-ProteinMPNN does not observe side-chain atoms and the C-alpha separations remain non-overlapping, so the result is preserved as a CA-geometry pilot, but it is not the final physically matched control. The training/claim-freeze gate therefore remains **closed** pending symmetric physical treatment and at least one stronger matched inverse-folding comparator.

## Empirical baseline update — 5 October 2026

The literature gate remains a provisional pass only. The required empirical collision test has now been run with two official ProteinMPNN variants under matched A/B/C interventions.

The frozen CA-ProteinMPNN eight-complex pilot returned mean complex `Delta_pose = -0.218441`, bootstrap 95% interval `[-0.440068, -0.043551]`, with 2/8 complex means positive. A stronger predeclared full-backbone ProteinMPNN v_48_020 sensitivity then used a score-blind cohort with symmetric N/CA/C/O minimum-distance plausibility and returned mean `Delta_pose = -0.257271`, bootstrap 95% interval `[-0.488014, -0.033998]`, again with 2/8 positive complexes. Neither met the registered collision criterion.

These results mean **no ProteinMPNN baseline collision was established in the current pilots**. They do not prove absence of the capability in ProteinMPNN, PeptideMPNN, RedNet-like systems, or other data regimes, and they do not convert the bounded literature search into a novelty proof. The candidate mechanism may proceed only as a bounded experiment under the frozen narrow claim boundary in `docs/SUCCESSOR_CLAIM_BOUNDARY_20261004.md`.

Because Dockground Set 2 poses are unrefined, the next experiment must describe its geometry endpoint as supplied backbone-level interface geometry. Any all-atom physical-binding or affinity claim remains out of scope until symmetrically prepared physical alternatives and independent confirmation exist.
