# V49 KRAS preregistration — pre-outcome reproducibility amendment — 2026-10-11

**STATUS: PRE-OUTCOME. No RALGDS score table has been successfully opened or scored.**

This amendment fills one omitted implementation-level reproducibility constant in `docs/V49_KRAS_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md`.

The scientific protocol is unchanged.

## Frozen addition

For the 20,000-replicate residue-position block bootstrap defined in the preregistration, use NumPy `default_rng` seed:

`20261011`

The V49 source-only Mantel gate remains separately frozen at seed `20261010` and 5,000 permutations.

## Runtime provenance

The confirmation runner must record SHA-256 digests of:

- all six downloaded MaveDB score CSV payloads;
- all six RCSB FASTA payloads;
- the exact shared-mutation key list used for scoring.

These hashes are provenance only and may not be used to alter target choice, calibration anchors, thresholds, candidate grids or metrics.

No other preregistration field is changed.
