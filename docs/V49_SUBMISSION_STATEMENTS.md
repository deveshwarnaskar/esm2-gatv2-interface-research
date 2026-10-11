# V49 RA-SACT submission-facing statements

These are draft manuscript statements based only on the frozen repository evidence. Adapt formatting to the target venue without changing scientific claims.

## Data Availability

The study uses previously published public datasets and does not require release of a new protected biological dataset.

The canonical V49 development workflows pin their public source objects by cryptographic hashes recorded in the repository and in `docs/V49_REPRODUCTION_GUIDE.md`. The independent cyclin/SCAPER confirmation uses the public data associated with Örd et al., *Nature Communications* 16:7622 (2025), DOI `10.1038/s41467-025-62765-z`; the frozen mutational-scanning workbook is `41467_2025_62765_MOESM6_ESM.xlsx`, PMCID `PMC12356897`, SHA-256 `ba82948a298f2980cac41cc1c051dc9113938e2383a2d768dbcf810bf450a6da`. The corresponding Mendeley Data archive is version 4, DOI `10.17632/bs54ny7ns2.4`.

The original protected PINDER final holdout used elsewhere in the broader research program was not opened for V49 development, model selection, ablation, or the independent confirmation described in this paper.

## Code Availability

The frozen implementation, integrity workflows, independent-confirmation workflow, manuscript evidence package, and a standalone dataset-agnostic RA-SACT reference implementation are preserved in the project repository.

The canonical frozen V49 result is commit `72283a8b2c043b66a832a0e34b78028eb7308e02` on branch `research/v49-regime-adaptive-selector-20261010`, with protocol freeze `341b9186d125e9fcb687cc2635dd97c13ff77fe4`.

For readers who do not need the historical experiment stack, the compact reference implementation is `src/v49_ra_sact_reference.py`. Exact-regression tests in `tests/test_v49_ra_sact_reference.py` compare it against the archived V25/V36/V49 operators. GitHub Actions run `38140133160`, job `114472131962`, completed successfully.

Before formal submission, create a read-only release/tag at the final manuscript commit and replace branch-oriented wording here with that immutable release identifier.

## Reproducibility

The V49 development integrity workflow is GitHub Actions run `38077871933` and mechanically enforces the frozen data hashes and all ten R1 decision conditions. The frozen mechanism-ablation workflow is run `38112886403`. The preregistered independent cyclin/SCAPER confirmation is run `38139315394`, job `114469698405`, artifact ID `11702445460`, with artifact digest `sha256:c697dcd8039c5b63cbc6a9b5158dac1d9e162a3a3230bacfd46bd1fd6283ee7d`.

The independent workflow verifies ancestry of both the frozen V49 method and the preregistration before target outer scoring. Negative or aborted qualification attempts are retained in the repository rather than discarded.

## Computational Resources

The validated RA-SACT core is a lightweight non-parametric method. Its core operations consist of source-context candidate evaluation, small ridge solves, pairwise sequence-distance calculation, a 5,000-permutation source-only Mantel gate, and weighted source-landscape prediction. It does not train or fine-tune a transformer, graph neural network, diffusion model, ESM-2, GATv2, RFdiffusion, or ProteinMPNN as part of the validated V49 path.

Exact wall-clock and machine specifications should be reported from the final reproducibility workflows or venue-required environment logs rather than estimated retrospectively. The current GitHub Actions workflows use standard CPU-hosted runners for the V49 integrity, reference-regression, and publication-figure packaging steps unless a workflow explicitly states otherwise.

## Experimental / Wet-Lab Scope

The V49 work described in this manuscript is a computational re-analysis and method-development study over previously published public measurements. No new wet-lab experiment is claimed as part of the V49 evidence package. The manuscript should preserve this wording unless new experimental work is actually added before submission.

## Method Identity

RA-SACT is a non-parametric calibrated-transfer policy. The broader project history includes investigations involving ESM-2, GATv2, structural representations, and protein-design tooling, but those components are not part of the validated V49 core and should not be included in the final method diagram or title as if they were required by RA-SACT.

## Novelty Statement

The manuscript does not claim invention of few-shot protein-fitness prediction, DMS transfer, collaborative filtering, sequence-similarity weighting, mixture-of-experts/gating, target-aware source selection, or generic negative-transfer avoidance. The potentially distinctive contribution is restricted to the complete low-shot sibling-context landscape-completion access regime and the source-only reliability policy with exact experimental-only fallback. The literature review did not identify an exact formulation collision, but this does not constitute proof of worldwide novelty.

## Ethics / Safety Scope

The submission reports computational method evaluation and aggregate statistics on previously published non-sensitive protein-interaction datasets. It does not report actionable biological design, pathogen engineering, wet-lab optimization, or prospective generation of biological sequences.
