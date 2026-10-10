# Polar-satisfaction residual gate — frozen protocol — 2026-10-10

Status: external public-data mechanism audit; not a novel architecture. No candidate model training or sequence generation is authorized by this gate. Base project commit: 32987e940c5daf100fa00529353a3c785f2bcb99. Active/concurrent branches, PR #5/#6, original validation/final holdout and V8 confirmation remain untouched.

## Source and split

Cao et al., Nature 2022, doi:10.1038/s41586-022-04654-9. Public archive: https://files.ipd.uw.edu/pub/robust_de_novo_design_minibinders_2021/supplemental_files/experimental_data_and_analysis.tar.gz. Other required releases: computational_protocol_analysis.tar.gz and design_models_pdb.tar.gz in the same directory. Archive checksums and actual extracted members must be recorded.

Calibration targets: TrkA, FGFR2, EGFR, PDGFR, TIE2, IR, IGF1R. Development targets: IL-7Ralpha, CD3delta, TGFbeta. Preserve target-family and parent-scaffold identities; do not use source scores or experimental outcomes to reassign targets. Restrict to human targets. Do not open bZIP synthetic Table S3 or any protected project split for this gate.

## Admission checks before outcome analysis

Require linked parent/single-mutant identities, position, measured binding phenotype for both variants, and released per-variant Rosetta ddG, contact molecular surface (CMS), and explicitly documented buried-unsatisfied-polar atom count U (or a version-pinned publicly released scoring procedure and structures for both variants). A parent structure with a guessed mutant side chain is insufficient. Do not substitute AF confidence, amino-acid polarity, hydrophobicity or a guessed hydrogen-bond count for U.

Report schema/coverage first. If exact scores cannot be obtained with existing public machinery, stop as BLOCKED_REQUIRED_MECHANISM_FIELDS, not mechanism failure. If development counts fall below the minima, report COVERAGE_NO_GO without tuning.

## Frozen primary analysis

Pair each single mutant with its own measured parent against the same target. Require finite values, delta-U nonzero, abs(delta-ddG) <= 0.5 REU and abs(CMS_mut-CMS_parent)/abs(CMS_parent) <= 0.05 with positive parent CMS. Pair eligibility is determined without inspecting binding-effect signs.

If calibration adjustment is needed, use only an ordinary least-squares nuisance baseline on standardized ddG and CMS fitted on calibration targets. No residual/design head is fit. Primary endpoint is unchanged: concordance between sign(-delta-U) and sign(delta experimental binding), with higher released phenotype documented to mean stronger binding. Exact experimental ties count as 0.5. Do not select cases where the released baseline failed using the observed outcomes.

Require at least 200 eligible pairs and at least 20 unique mutated positions in each of the three development target families. Macro-average concordance equally over the three development families. Bootstrap entire parent-scaffold groups within each family, 20,000 draws, numpy default_rng seed 20261010, percentile 95% interval. A draw containing no eligible rows for a family is invalid and resampled; if this cannot support 20,000 valid draws within 100,000 attempts, stop as coverage no-go.

GO requires macro concordance >= 0.60, every family concordance > 0.50, and macro bootstrap 95% lower bound > 0.55. Any failed threshold is NO_GO; no post-hoc matching/coverage/threshold relaxation.

## Interpretation

This observational, baseline-matched gate tests residual association, not causal attribution, architectural novelty, binding-affinity calibration, or improved de-novo success. GO permits endpoint acquisition and another exact-mechanism audit only. Prior HBNet/Rosetta implementations remain acknowledged. Preserve every blocked/negative result.
