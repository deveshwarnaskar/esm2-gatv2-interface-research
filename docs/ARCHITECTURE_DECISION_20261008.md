# Architecture decision checkpoint — 2026-10-08

**Decision: CONDITIONALLY FREEZE THE TARGET-DIFFERENTIAL RESIDUAL MECHANISM FOR A PROSPECTIVE EXPERIMENT. NOVELTY IS NOT ESTABLISHED. TRAINING IS NOT YET AUTHORIZED.**

This checkpoint reconciles the V6 no-go evidence, concurrent recovery audit, fresh exact-mechanism literature audit, expanded measured-data audit and the V7 source inventory. It does not modify PR #5, PR #6, any prior negative result, historical exposed validation or the original final holdout.

## What changed since the V6 no-go

V6 correctly failed its protected paired-data family screen and its source freeze required eight independent components for a self-contained train/development/confirmation design. The AbDist fallback is also negative on its primary rank metric. Those facts remain true.

The 2026-10-08 expanded public-source audit then identified additional repeated-partner mutational datasets outside the original antibody-focused search. Under deliberately coarse counting there are now **8 provisional family components**:

1. Ras/KRAS;
2. bZIP/JUN;
3. SH3/Myo3-Myo5;
4. ParD antitoxin;
5. PDZ;
6. ATGL/patatin;
7. NF2/Merlin FERM;
8. immunoglobulin/HA diagnostics.

This reaches the old numeric eight-component prerequisite, but only provisionally. The deterministic binder+target homology graph, structure mapping, assay QC, protected-history overlap and source-byte pinning can still reduce the eligible count. Therefore this is a reason to continue the eligibility work, **not** a reason to start training immediately.

## What is already done and cannot be claimed as novelty

The exact-capability audit rejects all of the following as novelty claims:

- ESM-2 + GATv2;
- GATv2 or graph attention for protein interfaces;
- 20-amino-acid prediction/distributions;
- ProteinMPNN + target correction in the broad sense;
- target/antigen-aware inverse folding;
- target-conditioned sequence generation;
- measured mutation-effect prediction;
- complex inverse-folding likelihood correlated with DMS/affinity;
- multi-target, on-target/off-target or specificity-aware sequence design;
- generic assay/property-guided generation;
- generic quality/stability-versus-interaction decomposition;
- standard interaction/double-difference estimands.

The strongest collisions include Shanker/ESM-IF complex mutation scoring, target-conditioned PeptideMPNN, AgForce/AAMFM, ProDualNet, Odin-Multi, ProteinGuide, eSIG-Net, MutPred-PPI, SynFit and the JUN/KRAS/PDZ thermodynamic interaction maps.

## Narrow mechanism that remains testable

The only surviving architectural hypothesis is the full joint mechanism frozen in `docs/TARGET_DIFFERENTIAL_RESIDUAL_ARCHITECTURE_FREEZE_20261008.md`:

- hold the binder backbone fixed;
- freeze official binder-only ProteinMPNN as `P0(a_i|B)`;
- use a target/interface structural branch only for a per-AA correction `u_i(a;T,G)`;
- center/constrain `u` so target-common mutation quality cannot hide in the target-dependent branch;
- train the interaction part on repeated experimental same-mutation × multiple-target differentials or validated partner-specific residuals;
- output `softmax(log P0 + u)` rather than only a scalar mutation score;
- test on outer components where both binder and target families are absent from training/model selection.

No audited publication was verified as implementing **all** of those conditions together. That is an absence-of-verified-exact-collision, not proof that no such method exists anywhere.

## Current novelty verdict

### Actually supported now

There is a defensible **research gap/hypothesis** at the intersection of:

1. fixed-backbone generative inverse folding;
2. explicit target-structural per-AA residuals;
3. experimental partner-specific mutation supervision with the target-common effect constrained out;
4. family-disjoint generalization across multiple unrelated domain families.

### Still unproven

- that the joint mechanism is globally novel;
- that it performs better than full-complex inverse folding;
- that a 20-AA residual generator beats a scalar interaction predictor plus generic property guidance;
- that target geometry adds information after partner identity/sequence and mutation quality are controlled;
- that enough of the 8 provisional components survive deterministic structure/family eligibility;
- that any generated sequence improves binding experimentally;
- that RFdiffusion adds value; it remains outside the core experiment.

## Amount of architecture decision remaining

Conceptual architecture selection is approximately **80% complete**: the broad candidate space has been narrowed, the closest collisions are known, the data geometry is identified and the architecture/ablation protocol is frozen.

The remaining **20% is decisive rather than cosmetic**:

- deterministic V7 source/family/structure eligibility;
- exact executable feature/config freeze;
- matched baseline reproducibility checks;
- family-held-out experiment;
- only after a positive experiment, a final exact-mechanism novelty re-audit before any paper claim.

If the V7 deterministic eligibility screen drops below eight clean components, the present mechanism is **insufficiently testable under the frozen self-contained protocol** and must be downscoped without weakening the gate.

## Go/no-go ladder

1. **Now:** GO to deterministic V7 source/family/structure manifest.
2. **If >=8 clean components remain:** GO to executable config/baseline smoke tests on training-only data.
3. **If baselines and mappings pass:** GO to family-held-out training/evaluation under the frozen specification.
4. **If primary improvement gate fails:** NO-GO; preserve negative result and reject this mechanism.
5. **If primary gate passes:** still no automatic novelty claim; run a final exact implementation/code/patent/preprint collision audit and independent confirmation before writing a novelty claim.

## Highest-value next action

Pin the public processed source files and canonical sequence/structure mappings, compute the transitive binder+target family graph, and commit the outer connected-component manifest. Do not spend GPU budget before that gate is resolved.