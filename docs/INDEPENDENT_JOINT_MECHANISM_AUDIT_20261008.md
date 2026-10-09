# Independent evidence and identifiability audit — continuation checkpoint

Status: NO NOVEL ARCHITECTURE PROVED. Broad claim rejected; exact joint claim downscoped for insufficient identification/data. The concurrent nuisance-orthogonal successor remains an unproven hypothesis. No architecture training or final-holdout evaluation authorized by this checkpoint.

## Repository evidence and concurrency

Read the requested chat handoff first at `research/assay-interaction-v6-20261007`, initially `f103bac4f432f674cd1247a362929c3d75ca6f35`. Read the novelty update in that commit and the requested engine/data handoffs. The successor decision and post-V5 capability audit are on `research/post-v5-architecture-gap-20261007` at `0674ae279abaf7f9446f04617609a79cf241dbcc`; their absence on V6 is a branch-location issue.

During this session, another worker pushed:
- `3b12442c56f4cf0dc5817a7e6e569963d546f652`: completed frozen AbDist fallback.
- `6ef5153a1a5033fd2a701a7949f6ed5bf971844d`: broad-mechanism rejection and nuisance-orthogonal successor.

Both were read. This work adds separate files on `research/evidence-identifiability-audit-20261008`, based on 3b12442. It does not rewrite either concurrent commit, change PR #5/#6, relax gates, or read the sealed original holdout. The findings below supplement the concurrent audit rather than silently replacing its scientific claims. Check live heads again before integration.

## Exact-mechanism verdict

The scientific conjunction under review is: fixed backbone, binder-only inverse-folding prior, target/interface-dependent categorical correction, measured same-substitution target contrasts, independently grounded quality/interaction separation, and transfer to unseen binder AND target families.

**Reject the broad novelty claim. Downscope the exact conjunction until it is identifiable and testable.** The literature establishes substantive overlaps, beyond component names. This audit does not prove that one existing paper implements every clause of the conjunction. Conversely, absence of such a single paper does not make an integration novel.

The normalized 20-category output alone is not a scientific distinction: existing inverse folders already output categorical probabilities, and per-substitution utility predictors can be enumerated across categories and used to guide a prior. Native-residue recovery, utility ranking, and a calibrated experimentally grounded design distribution are different endpoints. A softmax supplies normalization, not empirical calibration.

The concurrent audit adds especially relevant shared-versus-partner-specific thermodynamic modeling and multimodal folding/binding inference. Its broad rejection is consistent with the evidence here. Its narrower hard-projection claim requires the qualifications below.

## Additional primary-source collision ledger

| Prior work | Mechanism actually supported by inspected source | Collision and limit |
|---|---|---|
| [BA-DDG / Boltzmann-Aligned Inverse Folding](https://arxiv.org/html/2410.09543v1), [official code](https://github.com/aim-uofa/BA-DDG/tree/dd677025c0fd504c69e094118633ea2a88359067) | Thermodynamic bound/unbound likelihood cycle and experimental mutation-effect alignment of inverse folding. Main text/methods and official README inspected. | Direct overlap with fixed-backbone inverse-folding prior, interaction correction, and measured mutation supervision. Monomer likelihood is not an experimentally measured general-quality control. |
| [StaB-ddG, ICML 2025](https://proceedings.mlr.press/v267/deng25d.html) | Binding energy modeled through complex-minus-partner folding energies; inverse-folding proxy and folding/binding measurement transfer. Proceedings abstract inspected. | Explicit quality-related folding/binding separation already exists. Full code/evaluation audit was not completed here; no assertion about all split details. |
| [DETANGO](https://www.biorxiv.org/content/10.64898/2026.02.03.703560v2.full), [official code](https://github.com/luo-group/DETANGO/tree/dc3f13ec53b6191a4a89a5e3e6b5b23bf7b0d5d9) | Reprograms a language model to separate stability and functional plausibility with computational/experimental stability guidance. Primary indexed methods and official README inspected. | Reject generic stability/function residualization as novelty. Partner-conditioned, matched-cross-target inference is not established by the inspected evidence. Full article retrieval was blocked in the web reader. |
| [Blend and Disentangle](https://www.biorxiv.org/content/10.64898/2026.07.30.741764v1.full), [official code](https://github.com/DiasFrazerGroup/blend_and_disentangle) | Structural/physics stability estimates combined with evolutionary scores to separate folding and functional constraint. Primary abstract and official README inspected. | Another direct collision with calling an evolutionary-minus-quality score novel. Does not establish the full target-conditioned joint claim. |
| [MoCHI](https://link.springer.com/article/10.1186/s13059-024-03444-y) | Interpretable latent energetic traits and observation maps fitted jointly to overlapping multimodal DMS libraries. Article framework and methods inspected. | Shared folding and binding traits, nonlinear assay maps, and multimodal identification are prior art; a new structural network needs an additional demonstrated contribution. |
| [eSIG-Net](https://www.nature.com/articles/s41592-026-03086-x) | Specific-partner mutation-effect prediction using sequence encoders and discrepancy/contrastive interaction modeling. Main text/methods inspected. | Partner-specific mutation effects already modeled; does not establish fixed-backbone categorical design with measured quality controls. |
| [MutPred-PPI](https://github.com/rosstewart/MutPred-PPI) | Sequence/complex-graph inputs predicting interaction disruption for a variant and partner. Official README inspected. | Target-aware graph mutation prediction is established; output/task differs from experimentally identified categorical design. |
| [ProteinGuide](https://github.com/junhaobearxiong/proteinguide) | Property predictors guide pretrained generators including inverse folding. Official README and primary abstract inspected. | “A scalar predictor cannot affect a design distribution” is an invalid novelty distinction. |
| [SimBinder-IF](https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/btag548/8741721) | Frozen structure encoder with preference-trained inverse-folding decoder using measured binding outcomes. Primary article abstract inspected; earlier repository code audit preserved. | Assay-guided fixed-backbone sequence preference learning is prior art. Abstract reports held-out rank improvement with paired test p=0.188; do not cite it as strong statistical confirmation. |
| [Berry et al. / SpecificityStudio](https://www.biorxiv.org/content/10.64898/2026.06.10.731299v1.full) | Weighted differences between fitness models enrich altered-specificity variants. Primary indexed abstract and official repository inspected. | Reject model-score differencing for specificity as a next novelty claim. Generic subtraction is already proposed and benchmarked. |

Searches included joint phrases involving conditional logits, mutation contrasts, stability/function decomposition, nuisance orthogonality and Fisher projection. No exact full implementation of the concurrent hard-projection successor was verified in this bounded search. That is UNKNOWN prior-art status, not clearance or proof of novelty.

## Measured-data eligibility

Keep two counts separate: candidate systems before screening and independent eligible components after the frozen screen. Targets, rows, antibodies from the same lineage, and exact antigen sequence clusters cannot automatically be counted as independent families.

| Source | Defensible count/status | Decision for the current mechanism |
|---|---|---|
| Frozen V6 source set | 24 mapped candidates; 24 protected-family tainted; 0 clean components | Failed. Do not lower the threshold. External evaluation minimum five does not imply enough training data; preserve the stronger self-contained split requirements in the source freeze. |
| AB-Bind matched diagnostic | 51 matched same-substitution comparisons; only three binder systems; no independently measured matched quality control | Diagnostic only; no broad family transfer evidence. |
| AbAgym | 68 assay records, only five antibody-mutated records and at most four named binder systems in the committed audit | Mutation rows do not repair the family gate. |
| Anthropic V3 | No qualifying small-mutation fixed-backbone supervision under the preserved audit | Rejected source for this estimand. |
| AbDesign | 658 single-mutant rows, 14 structure panels, 13 exact antigen sequence clusters | Descriptive overlap-tainted fallback; neither quality disentanglement nor family-independent confirmation. |
| de Kanter et al. | Four systems with quality controls in the project audit; separately mutated sides, not a verified full factorial variant-pair matrix | Important prior art and possible diagnostic source; no newly verified eligible-family rescue here. |
| Public AlphaSeq systems in concurrent 6ef5153 | Two parent binder systems; concurrent worker reports extensive matched singles and frozen-screen taint | Preserve that audit as diagnostic. Raw parquet results were not independently rerun by this worker. |
| SEPIA | Primary paper reports 190 unique VHHs across rounds; this is not 190 independent eligible families | Main article, supplementary/data tabs and 36-page supplement inspected. No downloadable raw matrix was found in those inspected pages. Keep release/quality-control/family eligibility UNVERIFIED rather than assert no data exists. |
| SNOOPPI | Published positive/negative/unresolved PPI labels; official release links exist | Binary interaction resource, not verified quantitative same-substitution-plus-quality supervision. Zero families certified for the current gate by this metadata audit. |
| SpecificityStudio | Reference sheet has eight records and eight distinct protein identifiers, pinned to e84e08b30fe72572dfa215b75df8e8585112fd39; [Zenodo v1.0](https://zenodo.org/records/20820568) has raw/processed archives | Eight studies/proteins are not eight eligible binder-target family pairs. Diverse functional/substrate assays; quality-controls, exact structural matching and protected-family independence not verified. Candidate benchmark, not a gate rescue. |
| JUN/bZIP and KRAS multimodal diagnostics | Resources proposed in concurrent audit, with shared/partner-specific modeling already published | Useful to challenge identification in known systems; many partners within a system do not establish broad double-family transfer. No new family-qualified training cohort frozen. |

SEPIA round-two wording uses 11,425 both for total VHHs and for single mutants in different passages. Reported measured pairs are fewer than the full Cartesian product. Do not infer complete paired coverage from campaign totals. “Data quality” in the supplement refers to barcode-count adequacy; it is not an independently measured folding/expression/stability phenotype.

SEPIA inspected supplementary PDF SHA256: `0cb4b5755cae4b015eff7de9aee7dc6994fca01b412b42e7a274a51fbbc60f34`. No raw sequences or measurements redistributed in this checkpoint. Source/code licenses do not establish the licenses of every underlying assay.

## Completed AbDist artifact audit

AbDist was already completed by the concurrent worker under the frozen nested antigen-cluster protocol. This worker verified committed bytes, row identity, fold counts/grid membership, aggregate means and paired rank differences using a read-only stdlib script.

- 658 rows, 14 panels, 13 exact antigen clusters; manifest identities agree.
- Equal-panel Spearman: -0.07289120829612668; reported 95% interval [-0.2370554008791913, 0.08352794687315705].
- Median AbDist minus binder-only Spearman: -0.19941862253529796.
- Median AbDist minus complex-conditioned Spearman: -0.2598658334749256.
- Post-hoc constant-negative direction comparator: 0.738870493277625; AbDist: 0.7351759119968369. Twelve panels have equal accuracies. Equal accuracies do not prove identical predictions.

This post-hoc diagnostic is supplementary. It does not change the frozen primary metric, select an architecture, or supply a prospectively trained majority baseline. Raw CV fitting and bootstrap computation were NOT independently rerun here.

Exact digests and validation report are in `results/evidence_identifiability_audit_20261008/aggregate_validation.json`. The earlier recovery checkpoint records digest transcription errata in the concurrent human-readable result; original commits remain preserved.

## Identifiability verdict for the concurrent successor

Write an observed mutation outcome abstractly as generic contribution plus context contribution. Adding any shared mutation-dependent shift to the former and subtracting it from every context contribution leaves all observed outcomes unchanged. Matched target differences remove that shared term only under compatible additive measurement scales; target-dependent quality sensitivity, censoring and nonlinear observation maps can defeat that cancellation.

Thus matched contrasts can identify a relative interaction estimand under stated assumptions without identifying the full biological decomposition. A zero-sum gauge fixes a convention, not a measured biological truth. A binder-only inverse-folding score is not automatically a pure quality measurement.

Executed abstract counterexamples, recorded in `identifiability_counterexamples.json`, establish:
1. Distinct quality/context decompositions can give identical observations.
2. A hard projection can erase a real context effect if it overlaps a nominated nuisance direction.
3. Euclidean logit orthogonality does not imply finite probability-level invariance.
4. Even Fisher orthogonality at the prior can yield essentially zero first derivative (-2.78e-17) but a nonzero finite change in expected nuisance score (-0.5704 in the synthetic example).

These are arithmetic counterexamples with three anonymous categorical states, not protein experiments. They qualify the concurrent “non-leakage by construction” statement: the nominated local field can satisfy its algebraic constraint, while biological independence and finite distributional invariance remain unproved. They do not establish that the constrained model is useless.

## Downscoped next work and decision remaining

Do not freeze a new sequence architecture yet. The next narrower defensible question is an **evaluation question**, not a claimed architecture invention:

> Under independently measured nuisance controls and explicit assay observation maps, does a constrained context residual retain genuine context signal and improve held-system prediction relative to an equally sized unconstrained residual?

Before a learning run, pin a benign diagnostic dataset, its quality-control definition, exact matched observations, family labels and provenance; distinguish development data from future independent confirmation. Do not manufacture a calibrated sequence distribution from scalar utility without specifying and testing the utility-to-probability link.

Matched comparison plan: shared-only quality model; unconstrained context residual; the concurrent projected residual; established multimodal energetic model where applicable; the already preserved inverse-folding and sequence controls. Compare identical observations, capacity and tuning budgets. Separately report matched-contrast error, finite-update nuisance dependence and retention of context signal. Target shuffle/wrong-context checks are falsification controls, not a substitute for independent measured quality. Fit nuisance directions on training data only. A test-fitted nuisance basis or retrospective family screen invalidates confirmation.

Reject the projection interpretation if its claimed invariant fails at the endpoint actually reported, or if its apparent advantage is explained by discarded genuine signal or easier nuisance prediction. Only a demonstrated, reproducible gain that survives the final exact-mechanism audit can justify a later frozen architecture plan. Keep RFdiffusion and codon modeling out of this decision.

**Remaining decision work:** exact prior-art clearance for the narrowly defined projection hypothesis, actual measured-control diagnostic evaluation, and a genuinely independent binder/target family cohort. No percentage completion is defensible while the family cohort is absent.

**Next highest-value action:** pin a public quality-plus-multiple-context diagnostic source and its observation map; test the finite-distribution and overlapping-signal failure modes against matched baselines. In parallel, verify accessible family-independent assay metadata. Do not spend compute on a generator whose causal interpretation the available data cannot identify.

All failures remain durable: V5 0/270 across 0/9 families; V6 protected-family failure; Anthropic and AbAgym limitations; AbDesign overlap; and the negative AbDist primary result. The original final holdout remains sealed.
