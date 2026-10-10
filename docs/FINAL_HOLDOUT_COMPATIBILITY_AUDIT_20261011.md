# Final-holdout compatibility audit — 2026-10-11

**Status: OUTCOME-BLIND INTEGRITY CHECK. V49/R1 remains frozen PASS. The original protected PINDER test split remains SEALED.**

## Why this audit exists

The final development method is now V49 Regime-Adaptive Sequence-Calibrated Transfer (RA-SACT). Before filling the V48 preregistration, the reserved holdout must be shown to measure the same task and access regime as the frozen method. A test set must not be opened merely because it was historically called the “final holdout.”

## Original protected holdout in the repository

The earliest protected holdout is the test split of the larger PINDER geometry-diagnosis cohort. Its frozen cohort checkpoint records:

- source: PINDER 2024-02 full release index;
- index SHA-256: `ced1936c4f36ea79161579df8d4b23bb4862b9c88f30af9defeeb85af99adac4`;
- metadata SHA-256: `3e3cfdc21d6c685891d6732edda13fea9d5566d056dfea56a2ae902ab80b4e6c`;
- frozen manifest content SHA-256: `446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f`;
- retained counts: 292 train / 58 validation / 58 test complexes;
- explicit verification: `final_holdout_scored = false`.

That cohort was constructed for the earlier structural masked-residue geometry diagnosis. Each record is a protein-complex structure pair with split/family/homology provenance. Its task is masked amino-acid recovery under structural/interface conditioning.

## V49 / RA-SACT input contract

RA-SACT instead requires, for one fixed mutable protein:

1. complete or sufficiently overlapping mutation-effect landscapes measured across multiple sibling interaction partners/contexts;
2. exact context/partner sequences for the sequence-distance channel;
3. a previously unseen target partner/context;
4. a tiny target-specific calibration panel selected without reading the target query outcomes;
5. prediction of the remaining held-out target mutation landscape;
6. a training-only regime gate that either selects sequence-calibrated transfer or falls back exactly to the experimental-only ACST/SIMPLE_SELECTOR family.

The frozen primary metric is partner/context-level mutation-landscape ranking (Spearman), not masked-token NLL on native structures.

## Compatibility decision

**The original PINDER test split is not a valid final confirmation set for RA-SACT.**

Reason: PINDER supplies protein-complex structures and native sequences, but the frozen PINDER holdout does not supply the required matrix of experimentally measured mutation effects for the same mutable protein against multiple sibling partners plus a sparse calibration panel for a held-out partner. Therefore RA-SACT cannot be scored on that holdout without changing the scientific task.

Opening the PINDER test outcomes now would consume a genuinely untouched resource while answering the wrong question. It remains sealed and is not repurposed.

## Consequence for V48

The existing V48 skeleton correctly forbids final-holdout access until the data identity, mapping, access budget, model-selection rule, baselines, metrics, statistics, and exact interpretation thresholds are all frozen. The repository currently contains no outcome-blind, RA-SACT-compatible final-family identifier satisfying those fields.

Therefore the final preregistration cannot be truthfully completed by copying the old PINDER identifiers. Doing so would be a protocol error.

## Bounded resolution — no V50 architecture search

Architecture search remains closed. The only allowed next step is **outcome-blind final-family qualification**. A public PPI-DMS collection may be used only to identify a new family from metadata/mutation identities before any target outcome values are inspected.

The qualification rule is frozen here before probing candidate scores:

1. binding/PPI assay only;
2. exact same mutable reference sequence represented against at least three distinct partner/context sequences, with at least four preferred;
3. at least 200 common single-amino-acid mutation identities across all retained contexts, unless the assay’s complete physical library is smaller, in which case at least 80% common coverage is required;
4. partner/context identity and sequence must be recoverable without using target outcomes;
5. exclude project-used systems/sources: JUN/bZIP, Myo3 SH3, ParE3/ParD3, EnvZ/OmpR-RstA-CpxR, KRAS six-partner development data, Hsp90 development data, and every exact publication/data object already scored in the repository;
6. choose among eligible families deterministically by: most distinct contexts, then largest common single-mutant set, then lexical family identifier;
7. choose the final target context by SHA-256 ordering of the immutable partner identifier, not by any outcome statistic;
8. no target outcome column may be read until a complete V48-compatible preregistration for the selected family is committed;
9. source-context outcomes may be read only after family/target selection is frozen, and only for the already-frozen training-only RA-SACT rules/support selection;
10. if no family qualifies, record `FINAL_CONFIRMATION_ABORT_INTEGRITY_NO_COMPATIBLE_HOLDOUT`; do not reopen architecture search and do not weaken these qualification rules after seeing candidate outcomes.

BindingGYM (Zenodo `10.5281/zenodo.12514160`) is the first metadata-only collection to probe because it is explicitly binding-focused and records interacting partners. The probe must initially inspect only archive structure, assay metadata, sequences/identifiers, and mutation identities—not binding-score columns.

## Claim boundary

A newly selected public family would be a **prospectively frozen external confirmation selected after development but before its outcomes are inspected**, not a holdout reserved from project inception. The manuscript must say this explicitly. The original PINDER final test remains untouched for the older structural geometry task.
