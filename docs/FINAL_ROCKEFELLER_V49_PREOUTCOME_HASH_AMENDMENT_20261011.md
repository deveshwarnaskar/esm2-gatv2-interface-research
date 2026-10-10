# Rockefeller V49 pre-outcome infrastructure amendment — 2026-10-11

**STATUS: `OUTCOME STILL SEALED`. This amendment corrects one transcription-only partner-representation SHA-256 before any Rockefeller escape outcome bytes were downloaded or inspected. No scientific choice changes.**

## Why this amendment exists

The preregistered one-shot workflow on `research/final-rockefeller-prereg-20261011` (run `38080753598`) stopped in the RCSB partner-representation integrity step. The subsequent outcome download and scoring steps were skipped. Therefore no C144 escape outcome was opened by that failed run.

The failure was traced outcome-blind to the LY-CoV016 / CB6 representation hash. The original outcome-blind qualification run `38079902519` had already computed the representation from RCSB entry `7C01` and logged the exact value:

`a8ceaf05e5e5efc7618987abb21791d64cd5b8d087a37a2e74c6124ba6504851`

The qualification used the two CB6 chains with lengths `217` and `233` and chain SHA-256 values:

- `7c49c2a44244d65ec05f164721869e80b1f17e2be73cebe8baa7a2bd1f73f3b4`
- `d25649bf15ae73c47c4de10956542e0978a1758ebf33e489e9f91e9dbff57957`

The later prose/JSON transcription and first one-shot workflow accidentally omitted one `e5` substring and used:

`a8ceaf05e5efc7618987abb21791d64cd5b8d087a37a2e74c6124ba6504851`

This was a bookkeeping/transcription defect, not a change in sequence source or representation rule.

## Independent pre-outcome confirmation

A separate diagnostic on branch `research/final-rockefeller-preoutcome-repair-20261011`, run `38081079672`, re-fetched only official RCSB polymer FASTA and did not access assay outcomes. It reproduced all seven frozen representations. Six matched the preregistered text directly; LY-CoV016 reproduced the qualification-run value above and isolated the single typo.

The diagnostic also confirmed the exact same two CB6 chain hashes and total representation length `450`.

## Frozen scientific choices remain unchanged

This amendment changes **only** the expected LY-CoV016 representation hash string used by the integrity guard. It does not change:

- final architecture: V49 RA-SACT;
- qualified family or seven antibody contexts;
- target identity: C144;
- six source contexts;
- PDB identity or sequence-representation construction rule;
- treatment of deposited `X`;
- normalized Levenshtein sequence distance;
- 19-label support budget or source-only support-priority rule;
- ACST or SACT candidate grids;
- training-only Mantel gate, permutation count, alpha, or seed;
- inner-selection algorithm or tie handling;
- primary/secondary metrics;
- RBD-position block bootstrap, replicate count, or seed;
- PASS / INCONCLUSIVE / FAIL / ABORT definitions;
- frozen scorer or scorer tests;
- protected original PINDER holdout, which remains sealed.

The repair workflow must prove the frozen scorer and tests are byte-for-byte unchanged relative to implementation commit `ab2e9aa1f0b6994dafebe6ccf9c22fb9572ac8bf`, reconstruct all seven representations from RCSB, enforce their hashes using the corrected qualification-derived LY-CoV016 hash, and only then release the already-pinned outcome object.

The preregistration explicitly permits a rerun after a demonstrated pre-scientific infrastructure/integrity defect with scientific choices unchanged. This amendment records that defect and repair before outcome release.
