# Paired-objective identifiability and inference-contract addendum — 2026-10-08

Status: frozen independent audit decision and reviewable contract proposal; not a replacement of the concurrent architecture freeze. Novelty claim: NONE. No architecture training, biological sequence generation, mutation ranking or protected holdout access occurred.

## Authoritative snapshots and scope

Read the current architecture specification and executable residual scaffold at exact-interaction branch commit f3d956fd4b4b8ea69ef87e6ff42290245bc6f460. V6 remains 6ef5153a1a5033fd2a701a7949f6ed5bf971844d. This addendum is additive on the evidence-identifiability branch/PR #7. PR #5/#6 and concurrent branches are not edited.

The user's core fixed-backbone architecture remains the subject: frozen official binder-only ProteinMPNN prior P0 plus a target/interface 20-category residual, with optional ESM-2 control features. Across-target centering is a later experimental convention, not something that proves novelty or biological disentanglement.

## New executable evidence

Reproducer: scripts/research_audit/check_paired_objective_contract.py.
Result: results/evidence_identifiability_audit_20261008/paired_objective_contract.json.
Command: python scripts/research_audit/check_paired_objective_contract.py --output /tmp/paired_objective_contract.json

Anonymous categorical arrays only; 20 categories, three contexts, seed 20261008. This tests algebra, not proteins.

1. Adding or changing any target-independent prior leaves the paired log-odds contrast unchanged (maximum numerical error 4.44e-16), while changing the final probabilities by as much as 0.445726 in this constructed example.
2. Across-target centering leaves those contrasts unchanged. The squared contrast-loss gradient is also unchanged after applying the centering chain rule (maximum numerical error 1.42e-14).
3. At one position, complete reference-category transitions across three contexts identify 38 interaction degrees of freedom after the two gauges. Five observed transitions identify only 10, leaving 28 interaction directions unidentified. The result assumes the same mutation background and connected reference comparisons; it is not a claim about actual source coverage.
4. The raw scaffold can return exactly zero at a position without interface messages in one target. Across-target centering then creates a nonzero correction there if another context has a message. Maximum absolute correction is 1.122718 in the anonymous example. Reapplying that target's contact mask changes the measured contrast (maximum change 1.780709); it is a different operator.
5. A singleton target panel centers every correction to zero.

For fixed parameters, the paired contrast from final log probabilities is:
[log P_t1(a)-log P_t1(w)] - [log P_t0(a)-log P_t0(w)]
= [v_t1(a)-v_t1(w)] - [v_t0(a)-v_t0(w)].
Both log P0 and the category-dependent panel mean cancel. Normalization constants cancel inside each log-odds difference.

Changing P0-derived inputs, model initialization or a KL/native regularizer can change learned v. Such differences are indirect training effects and must be described as such. These checks do not assert that all separately trained ablations are identical.

## Frozen audit requirements for a panel-centered implementation

The following is a concrete proposed resolution. It requires explicit integration into the concurrent freeze/config before any architecture experiment; merely reading this addendum does not authorize training.

- Represent raw target correction as v. Apply the per-category offset gauge, then u_t(a;C)=v_t(a)-sum_c w_c v_c(a).
- Declare the full inference conditional P(a|B,T,G,C,w). C is an outcome-blind, ordered, source-pinned reference panel and includes all required graph/coordinate inputs. The target-only notation is insufficient for this version.
- Freeze C and normalized weights before model results. Equal weights are the default proposal. Availability-based exclusions come from prior structure QC; log every exclusion. Do not change the panel in response to predictions or mutation outcomes.
- Reuse the same panel and weights for every substitution in the same source/background/outer fold. A held-out family may supply its preregistered input structures/panel, but no held-out labels or quality readouts to the structural generator.
- With fewer than two structurally eligible contexts, mark the panel-centered interaction prediction unavailable. Do not silently treat its zero residual as a successful target-specific prediction.
- Preserve raw empty-message v=0. Label centered u as panel-relative: it need not be zero in that target. If the project instead requires final P=P0 whenever the current graph is empty, choose and freeze a different operator and rerun the contrast/mask checks. Do not combine incompatible invariants.
- Specify KL/native penalties on final centered P, if used, separately from penalties on raw v. Tune coefficients only in eligible training-derived folds.
- Log panel hashes, weights, target order, coordinate hashes, design mask, prior revision/weights and regularization domain in every result.

An alternative single-target contract can use the raw residual and omit panel centering. That retains the user's target-only probability formula but leaves a target-common category field unidentified by the contrast data. Its value is chosen by a prior/regularizer or additional measurements, not discovered by paired differences alone. This alternative must be a separately labeled configuration, not a silent fallback.

## What each ablation can establish

| Comparison | Paired contrast at fixed v | Additional evidence required |
| --- | --- | --- |
| P0 added versus removed only at output | Exactly unchanged | Final-distribution behavior and independently measured protein-quality/design endpoint |
| Panel centering versus no centering only at output | Exactly unchanged | Panel dependence, distribution calibration, or explicitly changed regularization during fitting |
| Target/interface inputs removed | Can change | Matched information/parameter budget and family-disjoint contrast evaluation |
| Scalar head versus 20-category head | Can change | Same measured transitions, features, split and optimization budget |
| Separate quality head trained but otherwise uncoupled | Does not change interaction output by construction | Quality-head validation; this alone cannot demonstrate quality removal from interaction scores |
| Source-specific nonlinear measurement adapter | Can change estimand/fitting | Prospective adapter, source uncertainty, matched scalar adapter baseline and held-out quality diagnostics |

A5 and A11 of the concurrent freeze therefore cannot, by themselves, establish the generative mechanism using the paired primary score. Do not remove them; report their exact scope and add an endpoint that sees the claimed mechanism. Quality-head fitting alone is also insufficient to substantiate the stronger disentanglement claim.

## Supervision and data gates

Keep direct assay phenotypes, inferred thermodynamic parameters and independent quality measurements as three separate provenance fields. The PDZ crosswalk already verifies that all 1578 directly joined original-background substitutions are included among 3695 inferred paired-energy substitutions. The pinned 2025 raw archive supplies direct original-background abundance for 1725 of those 3695, not all of them. Absence in this snapshot does not invalidate inference from other backgrounds.

Observed target differences can retain measured quality association: the existing NHERF3 block-2 diagnostic has Spearman 0.502761 versus measured abundance. Its exploratory abundance-only held-position OLS improves MSE by 13.772% in that block, with no improvement in the other two testable blocks. These are one-family diagnostics; they do not establish causality, architectural performance or family transfer.

The concurrent source inventory still says training_authorized=false and eight components are provisional. More recent materializations supersede stale per-source inventory fields, but do not complete the family graph:
- PDZ: two repeated-target systems, one family; objective/index dry run only, not demonstrated structural/family eligibility.
- JUN/bZIP: one family; 573 substitutions in at least two of 52 contexts, with a smaller prospective five-structure panel. Predicted structural provenance and physical versus synthetic sequence fields remain explicit.
- SH3: four domain/locus backgrounds, eight partners, one homologous family; repeated-partner measurement mapping passes, partner complex-structure gate remains pending.
- KRAS: five of six frozen structural contexts pass rigid fixed-backbone harmonization; SOS1 fails with seven severe clashes and stays excluded. This is a structural gate, not measured-model performance or completed family-disjoint eligibility.

Do not count structures, partner names, backgrounds or mutation rows as independent outer components. The present inspection does not certify all eight candidate components for training. No V5/V6 thresholds are relaxed.

## Exact-mechanism prior-art verdict and next narrower candidate

Already established:
- BA-DDG: experimental binding-effect supervision of inverse-folding likelihoods with an explicit bound/unbound thermodynamic cycle. ICLR 2025, https://proceedings.iclr.cc/paper_files/paper/2025/hash/2e10d50dfd2a9d52c06fbcd4ed89a022-Abstract-Conference.html .
- MoCHI: shared folding and partner-specific binding traits with nonlinear assay observation maps, including abundance and six-partner KRAS measurements. Genome Biology 2024, https://doi.org/10.1186/s13059-024-03444-y .
- MAVE-NN: latent genotype-phenotype models plus learned measurement processes, including thermodynamic folding/binding models. https://pmc.ncbi.nlm.nih.gov/articles/PMC9011994/ .
- DGIF: property-guided inverse folding using an auxiliary discriminator to alter internal states. Advanced Science 2026, https://doi.org/10.1002/advs.75988 . Publisher full text confirms independently trained thermostability/solubility predictors guiding frozen ESM-IF1 history states. Its discussion treats protein-complex guidance as a future extension. Official code README at aweqardf/ESM-IF1-DG@8c360a14d26d45c10c6c0f2a42115b6e17c5f48f exposes those property controls. This establishes the broad property-guidance collision; it does not establish the project's exact repeated-partner mechanism.
- Existing audit collisions (StaB-ddG, DETANGO, BlendAndDisentangle, ProteinGuide, specificity/multistate design and old target-aware CIGAT) remain in force.

The joint search used variants of inverse folding + multi-partner mutation measurements + shared folding/abundance + latent measurement model + category probabilities. It did not verify one source containing every proposed constraint. That absence provides no novelty clearance. The new DGIF lead was assessed using the publisher full text and pinned official README; deeper executable baseline integration remains open. Generic property guidance is already excluded as novelty.

Next narrower testable hypothesis: a structural residual predicts partner-specific latent effects across new families while a source-native observation adapter accounts for nonlinear assay quality coupling, compared with an information-matched scalar predictor using the identical adapter. This is a prospective empirical hypothesis; MoCHI/MAVE-NN already supply the adapter idea. Do not rebrand the adapter as a new architecture or assert causal identification without validating its assumptions.

Decision:
- REJECT broad integration/centering/quality-head novelty claims.
- DOWNSCOPE the existing primary endpoint to a target-differential predictor experiment until a generative/quality endpoint is frozen.
- RETAIN the exact joint architecture as an unproved candidate; neither reject it as definitively already done nor certify it novel.
- SEARCH/TEST the narrower measurement-aware structural-residual hypothesis against the established adapter/scalar/IF baselines before attributing any gain to sequence generation.

## Work remaining and immediate next action

Three unresolved blocks remain: (1) integrate an explicit inference/regularization/contact contract and source adapters; (2) finish protected-family connected components, structures and matched runnable baselines; (3) run those frozen family-held-out comparisons and an endpoint that can evaluate the prior/distribution/quality claims.

The next highest-value action is contract integration plus a score-blind, per-position mutation-transition coverage/rank manifest on already materialized human-protein sources. Rank coverage is a supervision diagnostic, not a reason to select sources after model performance. Full architecture training remains blocked by the existing repository gates, not by a request for new plugins.

AbDist is completed and negative under the frozen protocol; do not rerun just because chat restarted. All prior negatives and the original final holdout remain preserved.

## Completed per-position label-support audit

The score-blind human-PDZ coverage audit is now committed in scripts/research_audit/audit_pdz_transition_support.py and results/pdz_measured_control_diagnostic_20261008/transition_support.json. All mutation identities match the pinned physical WT and canonical alphabet. No individual mutation rankings or scores are redistributed.

| Supervision tier | PSD95-PDZ2 full 19-transition positions / 90 | NHERF3-PDZ1 full 19-transition positions / 106 | Distinct non-WT transitions, both domains |
| --- | --- | --- | --- |
| Direct original-background paired targets | 9 | 14 | 2029 |
| Direct paired targets plus direct quality | 2 | 14 | 1578 |
| Source-inferred paired energies plus folding labels | 83 | 102 | 3695 |

For the two-context WT-star design, direct paired-target contrasts span 2029 of 3724 possible position/category interaction directions. Requiring direct quality leaves 1578. Inferred energy labels span 3695, leaving 29 unobserved directions. These are algebraic coverage counts, not confidence estimates. Source energy inference uses a broader experimental context than the original-single-mutant archive, so its larger coverage is not an error.

Position/category coverage and family generalization are separate gates: both domains still contribute one PDZ component. Structure and protected-family eligibility remain unverified here.
