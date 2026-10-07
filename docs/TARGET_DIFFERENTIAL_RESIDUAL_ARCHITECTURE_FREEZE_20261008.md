# Target-differential residual inverse-folding experiment — frozen architecture specification

**Freeze date: 2026-10-08. Status: EXPERIMENTAL HYPOTHESIS ONLY. Novelty claim: NONE.**

This file freezes the smallest architecture and matched ablation plan that survived the 2026-10-08 collision/data audits. It is intentionally descriptive rather than branded: an acronym or implementation detail is not evidence of novelty.

The original CIGAT final holdout and historical exposed validation are **not** model-selection data for this experiment. PR #5, PR #6, V5/V6 negatives, Anthropic V3 negatives, AB-Bind diagnostics and the AbDist negative result remain preserved.

## 1. Scientific question

For a fixed binder backbone and a measured mutation that has been assayed against multiple protein partners, can a model learn the **partner-specific change in amino-acid preference** that remains after removing mutation effects that are common across partners, and can that learned interaction residual generalize to binder/target family components not seen during fitting?

The experiment does not ask whether target-aware inverse folding exists; it already does. It does not ask whether quality and interaction effects can be decomposed; that already exists. It asks whether the specific *generative residual mechanism below* adds reproducible family-held-out value over those established alternatives.

## 2. Fixed input/output contract

For assay system `s`, binder residue `i`, amino acid `a` and target context `t`:

Inputs:

- canonical binder backbone `B_s`, with N/CA/C/O where available;
- fixed design-position mask `M_s` frozen before looking at model performance;
- target structure and sequence context `T_{s,t}` plus provenance/uncertainty mask;
- target–binder interface graph `G_{s,t}` built by a single frozen geometric featurizer;
- optional source-provided quality covariates (expression, abundance, folding free energy, control-binder readout), used only in the nuisance/measurement model;
- optional frozen ESM-2 8M embedding as an ablation/control feature, never as the novelty claim.

Output:

- a normalized probability distribution over the 20 canonical amino acids at each designable binder position;
- separate logged tensors for the binder-only prior and target-dependent residual;
- a target-differential mutation score for measured substitutions;
- fixed residues copied exactly during sequence sampling.

No codon/nucleotide model is part of this frozen architecture.

## 3. Binder-only structural prior

Use the official frozen ProteinMPNN implementation and weights in **binder-only** mode to compute a per-position prior:

`z0_i(a) = log P0_i(a | B_s, fixed binder context)`.

`P0` is never fine-tuned in the primary experiment. Its job is to provide fold-compatible sequence preference independent of target identity.

The exact ProteinMPNN revision, weights, chain mapping, decoding/scoring semantics and random seeds must be pinned in the source manifest before training.

## 4. Target/interface residual branch

A separate interchain network receives only frozen target/interface features needed to model the interaction context and emits `u_i(a;t,G)` for 20 amino acids at each designable binder position.

The primary implementation may use GATv2 because the repository already contains tested graph machinery, but **GATv2 is not part of the novelty claim**. A matched generic message-passing/MLP aggregation block is mandatory as an architectural control.

### 4.1 Allowed geometric information

- target and nondesignable binder atom coordinates/local-frame geometry;
- inter-residue/inter-atom distances and invariant radial features;
- binder-local-frame directions where already validated;
- residue/atom chemistry, charge and element/category features;
- target amino-acid identity and sequence-context features;
- structure confidence/provenance masks for predicted coordinates;
- interface/contact masks frozen from geometry, not from labels.

### 4.2 Forbidden leakage into the primary target branch

- assay outcome or binder identity encoded as an ID embedding;
- the observed amino-acid identity at the **designable** binder position as an unrestricted shortcut feature;
- protected validation/final-holdout labels;
- family labels or target labels whose only function is memorization;
- model-selected design masks or post-outcome source inclusion.

WT identity is used only when computing a measured mutation transition/contrast after the 20-AA residual distribution has been produced.

## 5. Gauge and identifiability constraints

Two centering constraints are part of the frozen mechanism.

### 5.1 Per-target amino-acid gauge

For each position/target context, remove an arbitrary additive offset across amino acids:

`u_i(a;t) <- u_i(a;t) - mean_a u_i(a;t)`.

This leaves softmax probabilities unchanged but gives the residual a reproducible gauge.

### 5.2 Across-target interaction centering

Within a parent binder system with repeated targets, center the target-dependent residual for each position/amino acid across the assayed target panel using predeclared target weights:

`u_i(a;t) <- u_i(a;t) - sum_t w_t u_i(a;t)`.

This prevents a mutation effect that is identical across every target from being represented as target-specific interaction signal. Generic mutation quality belongs in `P0` or the separate nuisance/quality model, not in the centered target residual.

The no-centering version is a required ablation.

## 6. Final 20-AA distribution

The primary distribution is:

`P_i(a | B_s,T_{s,t},G_{s,t}) = softmax(z0_i(a) + lambda * u_i(a;t,G))`.

Primary freeze: `lambda = 1` during training/inference. Any temperature or residual scale calibration is learned/tuned only inside training-derived inner folds and then frozen for an outer component. No protected data may set it.

## 7. Measured interaction objective

For measured WT residue `w` and substitution `a` at position `i` against target `t`, the model's mutation-specific interaction shift is:

`delta_u(i,a,t) = u_i(a;t) - u_i(w;t)`.

For a pair of targets `t1,t0` measured in the same assay system/background:

`D_hat(i,a;t1,t0) = delta_u(i,a,t1) - delta_u(i,a,t0)`.

The measured endpoint is constructed using the source-valid within-assay mutation effect:

`d(i,a,t) = y(mut,t) - y(wt,t)`

and

`D(i,a;t1,t0) = d(i,a,t1) - d(i,a,t0)`.

Where a source publishes a validated thermodynamic model with separate folding/global and partner-specific binding terms (for example KRAS, JUN/bZIP or PDZ), those source-provided terms may be used directly under a separately logged loss adapter rather than being reinterpreted as a common absolute affinity scale.

### 7.1 Primary loss

Use a source-normalized, family-balanced robust regression/ranking loss on `D_hat` versus `D`, with each outer-training family contributing equal total weight. Assay-specific noise/censor handling is defined in the source manifest, not tuned from protected performance.

### 7.2 Quality/nuisance branch

If the source provides direct folding/expression/abundance/control measurements, fit a **target-independent** nuisance model `q(i,a,B)` from those measurements and log its performance separately. `q` is not added to `u` and cannot receive target identity.

If no direct quality measure exists, do not claim that quality has been measured. Across-target centering/differencing only removes a target-common component under the assay design; it is not a perfect folding measurement.

### 7.3 Regularizers

- optional KL from final distribution to frozen `P0` on unmeasured amino acids/design positions, tuned only inside training folds;
- optional native-sequence NLL as a secondary fold-preservation regularizer;
- no geometry/native-recovery endpoint can replace the measured interaction objective.

## 8. Combinatorial mutation landscapes

For CR9114/CR6261, ParD3 and any other combinatorial library, create one-step edges only between two assayed sequences differing by one amino acid in the same genetic background. The exact same edge must be measured in at least two target contexts before forming `D`.

Background sequence is treated as context/nuisance and cannot be split across train/test in a way that leaks an almost identical sequence into a held-out outer family. Outer family-component rules dominate all within-source edges.

## 9. Structural provenance

Every target/binder complex receives one of:

- `experimental_native_complex`;
- `experimental_homolog_transfer` with explicit mapping;
- `predicted_complex_frozen` with model/version and confidence;
- `structure_unavailable`.

Predicted structures are permitted for development only under a predeclared source rule. Experimental versus predicted status must be an analysis stratum. Missing target-context structures are never silently replaced with WT partner coordinates.

The primary model will not train on a source until its coordinate route and residue mapping pass deterministic checks.

## 10. Family-disjoint evaluation

Build a transitive graph connecting assay systems that share either a binder-domain family or a target-domain family under the frozen sequence/domain homology rule. Each connected component is indivisible.

Outer evaluation is leave-one-connected-component-out (or a prospectively fixed multi-component test if enough components remain). Thus a valid outer test component has neither binder-family nor target-family leakage from its training folds.

No original CIGAT exposed validation or final holdout is admitted. Those remain exclusion-only.

## 11. Primary endpoint and success gate

Primary endpoint: component-macro Spearman correlation between predicted target-differential score `D_hat` and measured `D`, computed per eligible outer component and aggregated with equal component weight.

Primary comparison: improvement over the **strongest predeclared matched baseline** using paired component-level bootstrap confidence intervals.

A positive architecture decision requires all of:

1. the lower bound of the 95% connected-component bootstrap CI for the primary improvement is > 0;
2. the improvement is positive in at least 80% of evaluable outer components (rounded up), preventing one family from dominating;
3. target-label shuffle / partner-swap negative controls collapse to null;
4. the residual branch improves the measured interaction endpoint beyond binder-only/full-complex IF and the strongest scalar interaction predictor under matched information;
5. no protected historical/final-holdout example was used for selection.

If these fail, the architecture is recorded as negative. No post-hoc threshold relaxation is allowed.

Secondary endpoints: sign accuracy, top-k beneficial enrichment, calibration/ranking by target, final sequence entropy/diversity, fold-prior KL and source-specific QC strata. They cannot override failure of the primary endpoint.

## 12. Predeclared matched baselines

B0. frozen binder-only ProteinMPNN `P0`.

B1. official full-complex ProteinMPNN using the same design mask.

B2. LigandMPNN protein-complex mode where the same input information is supported.

B3. complex ESM-IF mutation likelihood / Shanker-style scoring where structural format permits.

B4. sequence-only ESM-2 8M scalar multi-target mutation-effect head.

B5. target/interface graph model with the **same geometric features** but a scalar mutation-effect head instead of a 20-AA residual generator.

B6. direct 20-AA target-conditioned head trained without `P0`, matched for trainable parameter budget.

B7. generic property-guided `P0` candidate ranking/optimization (ProteinGuide information class) if public runnable code can be information-matched; otherwise document the exact reproducibility blocker before results.

B8. multi-target structural design/inverse-folding comparator (ProDualNet/Odin-Multi information class) if runnable on the frozen masks; otherwise document the exact blocker.

No baseline is omitted because it performs strongly on a pilot.

## 13. Required ablations

A1. target-blind residual branch.

A2. target structure removed, target sequence only.

A3. target sequence identity removed, geometry/chemistry only.

A4. interface atoms/contacts removed while keeping target-global context.

A5. no across-target residual centering.

A6. no explicit quality/nuisance covariates on sources where they exist.

A7. GATv2 replaced by matched non-attentional/message-passing block.

A8. ESM-2 8M features removed/added as paired control.

A9. target labels shuffled within source.

A10. measured target pairing broken by a predeclared wrong-target permutation that preserves marginal label distributions.

A11. `P0` removed and direct logits learned from scratch/equal-budget head.

## 14. RFdiffusion and codons

RFdiffusion remains outside the core experiment. If this fixed-backbone sequence mechanism survives, RFdiffusion may later supply candidate backbones under a new frozen protocol. RFdiffusion + ProteinMPNN is not a novelty claim.

Codon/nucleotide modeling is not part of this architecture. A protein-level substitution such as `L42Y` is represented as an amino-acid change. A future codon-aware direction would require its own prior-art/data audit and a separately frozen hypothesis.

## 15. Freeze decision

**Architecture decision: FREEZE FOR EXPERIMENT, NOT FOR NOVELTY.**

This candidate survives only because the 2026-10-08 audit did not verify an exact system combining all joint constraints. Nearly every component has close prior art. Therefore experimental evidence against the matched baselines and family-disjoint tests is mandatory before the project can argue that the joint mechanism is a defensible new contribution.

## 16. Next action

Do **not** start training from this file alone. First commit the machine-readable measured-source/family manifest, structure/mutation mapping checks and protected-history exclusions. Then run a one-family training-only alignment/normalization dry run, freeze the executable config and hashes, and only then launch the full outer-component experiment.