# V19 SH3 distribution confirmation — pre-fit input-integrity abort — 2026-10-10

**Status: ABORTED BEFORE MODEL FIT OR PERFORMANCE SCORING. This is not an architecture failure and not a pass. Novelty claim: NONE. Original final holdout remains SEALED.**

The protocol in `V19_REFERENCE_KERNEL_SH3_DISTRIBUTION_CONFIRMATION_FREEZE_20261010.md` required exact, order-preserving 59-residue mapping of each DMS WT SH3 sequence to its prospectively locked crystal structure before any fitting.

The check produced:

- Myo3 DMS WT: 59 aa, `PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK`.
- 1RUW chain A resolved sequence contains that exact 59-aa sequence at zero-based offset 2 within 69 resolved residues: PASS.
- Myo5 DMS WT: 59 aa, `PMFEAAYDFPGSGSPSELPLKKGDVIYITREEPSGWSLGKLLDGSKEGWVPTAYMKPHS`.
- 1YP5 chain A contains only 58 deposited/resolved residues, ending `...MKPH`; the terminal DMS Ser is absent: FAIL.

RCSB independently reports 1YP5 as a 58-residue deposited/modeled chain. Therefore official ProteinMPNN cannot supply a frozen structural prior for all 59 Myo5 DMS positions from the locked 1YP5 coordinates.

Under the frozen stop rule, the two-domain protocol is terminated **without fitting q and without reading any model-performance metric**. No alternate structure, imputation, residue dropping, or post hoc remapping is inserted into that frozen experiment.

Because this is an outcome-blind source-integrity failure rather than a model result, a separately frozen correction may use only the exact-mapping Myo3/1RUW native background while leaving all modeling, held-out-partner, weight-tying, metrics, and pass/fail thresholds otherwise unchanged. That correction must itself be committed before any model-performance scoring.
