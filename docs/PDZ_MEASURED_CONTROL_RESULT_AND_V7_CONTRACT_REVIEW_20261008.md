# PDZ measured-control result and current V7 contract review

**Completed diagnostic. Novelty claim: NONE. One PDZ family; original final holdout untouched.**

This checkpoint adds measured-data evidence to the prior abstract identifiability audit. It does not train or validate a sequence-design architecture. It preserves the concurrent V7 implementation/specification and dry run at `8b31a527570b770e5a81af857abf13489a902874`.

## Source and freeze

The official [PDZ analysis repository](https://github.com/lehner-lab/PDZ_homologs/tree/657054dda770465c108869e2b68e7035713c14b4) references [Zenodo record 15978782](https://zenodo.org/records/15978782), containing a 943,683,914-byte ZIP. The public archive retains its 2025 preprint name and the record was updated in July 2025. Results here describe that pinned release; they are not asserted to reproduce every final 2026 publication table.

Only ten specific original-background source members were extracted, with verified ZIP-member CRC and SHA256 pins. Exact HTTP ranges avoided downloading the complete archive. The publisher's full-archive MD5 was recorded, **not independently verified**. Do not describe member-level integrity checks as a full-archive check.

Source selection and descriptive endpoints were frozen in:
- `PDZ_MEASURED_CONTROL_DIAGNOSTIC_FREEZE_20261008.md`, commit `53b66870ac0bbc9f46c27d65473272652ff7ecbd`.
- `PDZ_DIAGNOSTIC_ENDPOINT_FREEZE_20261008.md`, commit `0010543825af6aa29d9554231e68b396ff0b5bd3`.

The scalar cross-fitting follow-up was separately frozen after seeing descriptive results, so it is explicitly exploratory:
- `PDZ_CROSSFITTED_SCALAR_DIAGNOSTIC_FREEZE_20261008.md`, commit `be911edd926a25baaad550e238c4185e8e464c5e`.

## What was actually matched

Join the same protein-level single-AA substitution, exact full AA sequence, and library block across two BindingPCA contexts and AbundancePCA. Validate the source mutation annotation against the unchanged reference protein. Reject stops, indels, nonstandard substitutions, ambiguous duplicate keys and nonfinite outcomes. Do not require one nucleotide change. Do not pool block-overlap observations as independent mutations.

| Domain | Two-target matched block/substitution observations | Also observed for abundance | Distinct substitutions with all three measurements |
|---|---:|---:|---:|
| PSD95-PDZ2, CRIPT/NMDAR2A | 687 | 378 | 378 |
| NHERF3-PDZ1, DAP-1/UHMK1 | 1,385 | 1,226 | 1,200 |
| Total | 2,072 | 1,604 | 1,578 |

Twenty-six NHERF3 substitutions appear in both blocks. They remain separate block observations, not additional distinct substitutions. No ambiguous within-block duplicate keys or mutation/reference mapping failures remained. The reference sequence hashes exactly match those logged by the concurrent PDZ dry run.

These are two homologous domains within **one coarse binder family**. Fixed-backbone structure eligibility and protected-family independence were not verified by this diagnostic. None of these counts is a clean-family training-gate pass.

## Empirical target-difference versus quality association

The endpoint is the first context's `fitness_norm` minus the second context's, compared with measured `fitness_norm` in AbundancePCA. It is a source-normalized growth/selection phenotype, not direct affinity or a free-energy measurement. Source normalization uses synonymous/stop controls and fitted affine transformations; this analysis did not independently refit the observation model.

| Domain / block | Matched observations | Residue positions | Spearman difference versus abundance | Descriptive residue-bootstrap 95% interval |
|---|---:|---:|---:|---|
| PSD95-PDZ2 / 1 | 359 | 42 | 0.0033 | [-0.1796, 0.1863] |
| PSD95-PDZ2 / 2 | 19 | 1 | -0.6211 | Undefined: one residue cluster |
| NHERF3-PDZ1 / 1 | 342 | 56 | 0.1184 | [-0.0545, 0.2967] |
| NHERF3-PDZ1 / 2 | 884 | 53 | 0.5028 | [0.3650, 0.6299] |

Bootstrap: 1,000 resamples of residue positions within each domain/block, numpy RNG seed 20261008. These intervals describe within-source sampling, not family transfer. No pooled independence claim or multiple-testing discovery claim is made.

NHERF3 block 2 supplies an empirical counterexample to assuming that subtracting two measured target phenotypes always yields an abundance-uncorrelated response. The association does not identify its cause: nonlinear assay response, selection, genuinely coupled effects, source normalization and other confounding remain possible. The near-zero PSD95 block-1 association likewise does not prove independence.

The initial script emitted a degenerate interval for the one-position PSD95 block 2. That first output is preserved as `initial_diagnostic_before_cluster_guard.json`. The verified final output sets its uncertainty interval to null, preserves the correlation/cohort, and preserves the bootstrap random stream for every nondegenerate block.

## Exploratory held-position scalar control

Five folds held all substitutions at a residue position together. Compare an intercept-only prediction of the target difference with an intercept-plus-abundance OLS prediction. Fit only on training positions. There is no hyperparameter search. Test-time abundance is an experimentally measured **oracle diagnostic input**, not a quantity available to a deployed sequence generator.

| Domain / block | Intercept-only out-of-fold MSE | Abundance OLS out-of-fold MSE | Relative MSE reduction | Residual versus abundance Spearman |
|---|---:|---:|---:|---:|
| PSD95-PDZ2 / 1 | 0.0291512 | 0.0293198 | -0.58% | -0.0285 |
| NHERF3-PDZ1 / 1 | 0.0464150 | 0.0464841 | -0.15% | 0.0113 |
| NHERF3-PDZ1 / 2 | 0.0295333 | 0.0254659 | 13.77% | 0.1889 |

PSD95 block 2 cannot support held-position fitting because all 19 substitutions occur at one position. It was excluded from this secondary fitting by the predeclared minimum-group rule, not because of its outcome.

This is evidence of transferable abundance dependence within the NHERF3 block, not a claim that abundance causally determines interaction differences. In-sample OLS residual Pearson correlations are approximately zero by algebra; held-position residuals and rank dependence are different checks. Neither decorrelation nor scalar prediction improvement validates a categorical projected architecture.

## Reconciliation with concurrent V7 PDZ counts

The concurrent dry run reports 1,686 PSD95 and 2,009 NHERF3 substitutions with source-inferred folding/binding energy labels, using final supplementary workbooks. This audit reports fewer **direct original-background measured phenotype** matches from the pinned archive.

Those counts represent different supervision/provenance and are not contradictory:
- model-inferred single-mutant energies can be constrained by additional double-mutant/background data;
- the source preprocessing explicitly constructs separate background-rescued tables where direct original-background coverage is sparse;
- a source-inferred folding term is not an independently observed abundance phenotype for every inferred single mutant;
- release versions and source filters differ; the identity crosswalk below reconciles the paired label counts without asserting identical final raw-phenotype coverage.

A read-only crosswalk independently SHA256-verified the concurrent final Supplementary Data 5 workbook (`49e3bfacb44ba4206c8dba72d6e6202e38a97a90ec0d7ce4a270ba13bb36c1cc`) and matched exact substitution identities:

| Domain | Final inferred paired + folding labels | Also direct original-background triple | Has direct original-background abundance | Lacks direct original-background abundance |
|---|---:|---:|---:|---:|
| PSD95-PDZ2 | 1,686 | 378 | 378 | 1,308 |
| NHERF3-PDZ1 | 2,009 | 1,200 | 1,347 | 662 |
| Total | 3,695 | 1,578 | 1,725 | 1,970 |

All 1,578 direct triples are included in the final inferred triples; zero are missing. The larger inferred-label count is therefore confirmed rather than refuted. There are 2,117 inferred triples without a direct original-background triple in this pinned archive. Some have direct abundance but lack one binding context; others lack direct original-background abundance. Double-mutant/alternate-background measurements may still support inference for them. This is not a statement that the source inference lacks experimental support or that final raw assay coverage cannot differ from the archived snapshot.

The machine-readable identity-count crosswalk is `supervision_count_crosswalk.json`. It publishes aggregate counts and pins, not individual mutation scores.

Do not replace missing direct measurements with inferred labels silently. Inferred-energy supervision can remain a declared diagnostic adapter, with its source-model assumptions and uncertainty. Its existence does not independently prove that a new network discovered biological quality/interaction disentanglement.

## Executed review of the current centered-residual specification

The concurrent specification now uses across-target centering rather than requiring hard nuisance/Fisher projection in the primary model. Review that current contract instead of assuming the older successor is still the primary implementation.

Let the raw category field be `u_t(a)`, and let `m(a)` be its weighted mean over a reference target panel. Centered values are `u'_t(a)=u_t(a)-m(a)`. The specified paired mutation score is:

`D = [u_t1(a)-u_t1(w)] - [u_t0(a)-u_t0(w)]`.

Substitution of `u'` cancels `m(a)-m(w)` exactly. Therefore:
1. Forward target-differential scores are invariant to across-target centering at fixed raw parameters.
2. The contrast objective alone does not identify a target-common category field.
3. A no-centering ablation cannot isolate that operator's direct contribution using this primary score alone.
4. Centering can still change the final category distribution, since the mean field is category-dependent.
5. Changing the reference target panel can change the distribution for an unchanged binder/target pair.

Executed anonymous-category examples verify both score invariances and reference-panel dependence. Expanding the panel changed a probability by 0.4329 in the synthetic example. That example is not a protein prediction.

Required clarification before a sequence smoke test: freeze the inference reference-panel contract, its weights and treatment of a single unseen target; specify whether regularizers act on raw or centered outputs. At fixed parameters the primary-score ablation is an equality check. Any training difference induced by KL/native regularizers must be attributed to those regularized paths, not to a demonstrated direct target-contrast benefit of centering. Panel stability/calibration requires a separate endpoint.

## Validation and scientific verdict

Validation passed: all ten selected byte pins; exact identity joins; independent Pearson/tie-rank arithmetic; preserved nondegenerate bootstrap intervals; one-cluster guard; fold assignment hashes and no position overlap; closed-form OLS versus least-squares predictions (maximum difference < 2e-16); out-of-fold MSE recomputation. This is consistency verification, not independent biological replication.

**What is new here:** a reproducible project diagnostic and a concrete contract audit, not a new architecture. Shared folding/binding inference and nonlinear observation modeling are already present in the source work and MoCHI.

**Still unproven:** architectural novelty, causal quality separation, a calibrated sequence-design distribution, fixed-backbone structural prediction benefit, and unseen binder/target family transfer. The provisional V7 eight-component inventory remains a candidate inventory until its deterministic gates pass.

**Next highest-value action:** reconcile direct versus inferred supervision and freeze the reference-panel/regularization contract before the concurrent structural/baseline smoke test. Then test the observation-model assumptions and obtain genuine independent-family coverage. Do not use new source totals or centering algebra as evidence that the architecture decision is complete.

All historical negatives, concurrent commits, PR #5/#6 and the original final holdout remain preserved. Results and validation are under `results/pdz_measured_control_diagnostic_20261008/`; scripts are under `scripts/research_audit/`.
