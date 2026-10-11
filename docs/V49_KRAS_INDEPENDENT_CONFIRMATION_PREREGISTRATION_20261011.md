# V49 RA-SACT independent KRAS confirmation preregistration — 2026-10-11

**STATUS: FROZEN BEFORE TARGET OUTER-SCORE ACCESS.**

This document prospectively freezes one non-sensitive independent confirmation test for the already-frozen V49 RA-SACT policy. It is evidence closure only. It does not authorize V50, architecture changes, threshold changes, candidate-grid changes, or use of the original protected PINDER holdout.

## 1. Candidate family and provenance

Independent family: the public KRAS multi-partner DMS/free-energy dataset from Weng, Faure & Lehner, *The energetic and allosteric landscape for KRAS inhibition*.

Canonical MaveDB experiment: `urn:mavedb:00000115-a`.

Exactly six binding-free-energy score sets are eligible:

- DARPin K55 — `urn:mavedb:00000115-a-1`
- DARPin K27 — `urn:mavedb:00000115-a-2`
- SOS1 — `urn:mavedb:00000115-a-3`
- PIK3CG — `urn:mavedb:00000115-a-4`
- RALGDS — `urn:mavedb:00000115-a-5`
- RAF1 — `urn:mavedb:00000115-a-6`

Each public record reports the same 188-residue KRAS reference and 3,553 variant entries. No target-specific score table was read to select the target or calibration panel before this freeze.

## 2. Outcome-blind qualification requirements

The test proceeds only if all of the following are true after downloading the six frozen public score sets:

1. all six records map to the identical 188-residue KRAS reference sequence;
2. after parsing canonical protein single substitutions, the exact mutation-key intersection across all six contexts contains at least 3,000 finite shared mutations;
3. each context contributes one deterministic partner amino-acid representation recoverable without outcome values;
4. at least five source contexts remain after deterministic target selection;
5. target calibration/evaluation sets are disjoint;
6. all V49 scientific thresholds and grids remain unchanged;
7. the original protected PINDER holdout remains sealed.

If any condition fails, record `KRAS_CONFIRMATION_ABORT_INTEGRITY` and do not substitute another target, dataset, threshold or calibration rule in this confirmation cycle.

## 3. Deterministic target selection

Target selection is outcome-blind.

Compute SHA-256 over the exact UTF-8 partner labels:

- `RAF1` -> `a27bb3709a08d9cceefbdaa825e9c40df5b4c08c5d104935beea15efea23d4c6`
- `PIK3CG` -> `b8a352707f3688fdebe61d77f1ff2bb55fbd0b0851be0f25f0fa139dc2a37851`
- `RALGDS` -> `51d8a2ef9c51686aebaa573252f7d9c09a8967bfd2e96bce061bf81618aa999e`
- `SOS1` -> `92bfad0f1dfbe1df9f16d67d2fe348a6beeeee06b2bde721e60a9fb3ffeeac45`
- `K27` -> `e01a2f64f30bc38400bfeb76287a5c12cce06411b87f7aade181761132cff97f`
- `K55` -> `97b410ba183645dd93b87b62d813007638a7943f2e7fb2da320f68a61ffcb7f9`

Choose the lexicographically smallest digest. Therefore the frozen independent target is **RALGDS** and the five source contexts are **RAF1, PIK3CG, SOS1, K27, K55**.

No alternate target is permitted after score access.

## 4. Partner sequence representations

Use only outcome-independent structural sequence metadata from the six complex structures cited with the source study:

- RAF1 — PDB `6VJJ`
- PIK3CG — PDB `1HE8`
- RALGDS — PDB `1LFD`
- SOS1 — PDB `1NVW`
- K27 — PDB `5O2S`
- K55 — PDB `5O2T`

For each PDB, retrieve the RCSB FASTA representation. Exclude chains annotated as Ras/KRAS/Rap-family small GTPase chains. From the remaining protein chains, deduplicate exact amino-acid sequences, sort by SHA-256 of the sequence, and concatenate unique partner sequences with no separator. Abort if no unique non-Ras protein sequence remains for any context.

The V49 sequence-distance operator remains normalized unit-cost Levenshtein distance. No embedding or learned representation may be substituted.

## 5. Shared mutation matrix

Download each frozen MaveDB score CSV from the public API endpoint `/api/v1/score-sets/{URN}/scores`.

Parse only canonical single-amino-acid substitutions in protein HGVS form. Use the exact intersection of mutation keys present with finite primary binding-free-energy values in all six contexts. Sort keys deterministically by `(position, reference_aa, alternate_aa)`.

The resulting matrix `Y` has shape `[6 contexts, M shared mutations]`.

No imputation is allowed. No mutation may be included in calibration if it is absent from any source context or the target.

## 6. Calibration panel

Calibration budget is frozen to **12 mutations**, matching the validated JUN V25/V49 low-shot protocol.

Using the five source contexts only:

1. compute the source mean for every shared mutation feature;
2. compute source residual variance for every feature;
3. sort features by descending variance, breaking exact ties by deterministic feature index;
4. take the first 12 mutation features as the target calibration panel;
5. all remaining shared mutations form the target evaluation set.

No RALGDS outcome value may influence anchor selection.

## 7. Frozen RA-SACT operators

### ACST family

Unchanged V49/V25 candidates:

- consensus;
- nearest calibrated source;
- KNN with `k in {2,3,5,10}` (with `k` clipped only to the number of available sources in a pseudo-target fold);
- softmax calibration weighting with scale `{0.1,1,10,100}`;
- full ridge with `lambda in {0.01,0.1,1,10,100}`.

Candidate selection uses leave-one-source-context-out inner Spearman over the five source contexts only.

### SACT family

Unchanged frozen grid:

- `tau in {0.1,1,10,100}`
- `beta in {0,0.5,1,2,4,8,16}`

Weighting remains `softmax(-d_cal/tau - beta*d_seq)`.

Candidate selection uses leave-one-source-context-out inner Spearman over the five source contexts only.

### Source-only reliability gate

Using only the five source contexts:

- `D_seq`: pairwise normalized Levenshtein partner-sequence distances;
- `D_land`: `1 - Spearman(source_landscape_i, source_landscape_j)`;
- statistic: Spearman correlation of upper triangles;
- one-sided Mantel permutation test;
- permutations: `5,000`;
- seed: `20261010`;
- eligible iff `rho > 0` and `p_one_sided < 0.05`.

If ineligible, return ACST exactly.

If eligible, select SACT only when its best source-only inner Spearman is **strictly greater** than the best ACST inner Spearman; exact ties return ACST.

## 8. Target scoring

After all source-only choices are frozen, reveal the 12 RALGDS calibration values, construct the selected predictor, and score only the disjoint RALGDS evaluation mutations.

Primary metric: Spearman rank correlation.

Secondary metrics:

- centered RMSE;
- top-10 overlap.

Uncertainty for the single independent target: 20,000 bootstrap replicates resampling residue positions as blocks. The primary confidence interval is the percentile 95% CI for target Spearman. If RA-SACT and ACST differ, also report a paired block-bootstrap 95% CI for `RA-SACT - ACST`.

## 9. Interpretation rules

A valid result is evidence regardless of sign.

- Gate eligible + SACT selected + positive matched gain: independent evidence for the positive sequence-aware branch.
- Gate eligible but ACST wins inner selection: valid conservative selection evidence.
- Gate ineligible + exact ACST equality: independent evidence for fallback/protection behavior.
- Negative outer performance with protocol integrity intact: preserve as a negative independent result; do not retune.

No minimum score is required for the run to be scientifically valid.

## 10. Stop rule

After the first valid RALGDS outer score is produced, do not change target, anchors, grids, gate, thresholds, sequence representation, bootstrap, or metrics on the basis of that score.

The architecture remains V49 regardless of the outcome. The original protected PINDER holdout remains sealed.
