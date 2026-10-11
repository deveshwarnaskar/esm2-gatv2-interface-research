# V49 RA-SACT reference implementation — 2026-10-11

## Purpose

`src/interface_esm/ra_sact.py` is the clean reference layer for the frozen V49 RA-SACT policy. It was added for reproducibility and packaging only. It does not reopen architecture search, change any calibration budget, retune any threshold/grid, or read the protected PINDER holdout.

The module deliberately **does not collapse the historical SACT operators into one retroactively cleaned-up formula**. Instead it exposes three named modes:

1. `CANONICAL_CENTERED_DIVISOR` — the paper-facing/prospective V49 form:
   `exp(-d_cal_centered / tau - beta*d_seq)`;
2. `HISTORICAL_JUN_RAW_DIVISOR` — the archived V36/V49 JUN form:
   `exp(-d_cal_raw / tau - beta*d_seq)`;
3. `HISTORICAL_SH3_CENTERED_MULTIPLIER` — the archived V37 SH3 form:
   `exp(-kappa*d_cal_centered - beta*d_seq)`.

The module also implements the conservative RA-SACT family decision: SACT is admitted only if the source-only gate is eligible and the best source-only SACT inner score is strictly greater than the matched ACST score. Exact ties and ineligible gates return ACST exactly, with no blending.

## JUN equivalence audit

The packaged operators were compared directly against the archived JUN implementations on the exact hash-locked public input and all 52 held-out target contexts.

Canonical successful Actions run:

- run: `38139134528`;
- job: `114469160207`;
- head: `980c59302ce2360d22ead9ced858443bedc57d66`;
- artifact: `ra-sact-reference-equivalence`;
- artifact ID: `11702084137`;
- artifact ZIP SHA-256: `20d8b80778fa5ee46743d87796d5ff62bcb8cf01e0589b1f83d06c47688784bb`.

Results:

- historical JUN mode byte-equal to archived V36 prediction on `52/52` targets;
- canonical centered mode byte-equal to the literal-freeze consistency-audit implementation on `52/52` targets;
- historical JUN prediction-matrix SHA-256: `f366b3ea13dab88a7d1eacf44b3896354133ea87a37b6b878a4f59486a1837b8`;
- canonical centered prediction-matrix SHA-256: `23d54df6fa2869b95967ac8d2402c47f11ad421241f10afe816025f7d78ecf68`.

The audit initially exposed a low-order floating-point mismatch in the centered helper because a vectorized row reduction changed NumPy reduction order relative to archived V25/V26 code. The packaged helper was changed to preserve the archived per-source reduction order. This was an exact-reproduction fix only; the mathematical definition and scientific choices were unchanged.

Machine-readable summary:

`results/ra_sact_reference_equivalence_20261011/summary.json`

Executable audit:

`scripts/experiments/audit_ra_sact_reference_equivalence.py`

Workflow:

`.github/workflows/ra_sact_reference_equivalence.yml`

## Source integrity

The successful JUN audit enforces:

- workbook SHA-256 `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`;
- partner-table SHA-256 `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da`.

## Interpretation

The new reference layer gives the project one auditable API without erasing the implementation history. It supports two different use cases explicitly:

- **new prospective/research reproductions** should use the canonical centered/divisor mode unless a new protocol freezes a different operator before outcomes;
- **historical checkpoint reproduction** must use the named archived JUN or SH3 mode appropriate to that checkpoint.

The JUN equivalence result establishes that packaging has not changed either the historical JUN predictions or the separately audited literal-centered JUN predictions.

A corresponding historical SH3 byte-equivalence audit is required before the reference package is considered complete.
