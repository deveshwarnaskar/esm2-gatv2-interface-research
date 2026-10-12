# V49 RA-SACT software and research readiness — 2026-10-13

## Decision

**Scientific status:** `A — PUBLICATION-CANDIDATE` under the narrow claim boundary.  
**Software status:** `RESEARCH-READY REFERENCE IMPLEMENTATION` after lightweight hardening.  
**Novelty status:** `NARROW_FORMULATION_PLAUSIBLY_DISTINCT; WORLDWIDE_NOVELTY_NOT_CERTIFIABLE`.

This readiness record does not modify V49 scientific behavior or authorize a successor architecture.

## 1. Implementation exists and is executable

The frozen final policy is implemented in:

- `src/v49_ra_sact_reference.py`

The module contains the complete dataset-agnostic V49 operators needed for the validated path:

- tie-aware rank/Spearman helpers;
- normalized Levenshtein partner-sequence distance;
- source-derived calibration/evaluation split;
- ACST candidate family and centered calibration matching;
- SACT candidate family and raw calibration + sequence weighting;
- source-only Mantel reliability gate;
- source-only ACST/SACT candidate selection;
- conservative expert union rule;
- `fit_source_policy(...)` for training/source-only decisions;
- `predict_unseen_target(...)` for an unseen target using only the frozen target calibration panel and target sequence.

The reference API does not accept target evaluation labels during source-policy fitting.

## 2. Exact historical equivalence

Canonical exact-regression CI:

- workflow run: `38140133160`
- job: `114472131962`
- result: `success`
- tests: `6 passed`

The regression suite compares the reference implementation against archived V25/V36/V49 operators for:

1. sequence-distance matrices;
2. ACST contexts and predictions;
3. SACT predictions;
4. Mantel gate outputs;
5. ACST and SACT source-only selectors;
6. final unseen-target outer prediction.

Numerical comparison tolerance is exact where applicable and `1e-12` for archived floating-point predictions.

## 3. Lightweight software hardening

The historical repository package still contains Torch/fair-esm dependencies from earlier ESM/GATv2 research. Final RA-SACT itself does not require them.

A lightweight research path was therefore added:

- `requirements-ra-sact.txt` — NumPy-only runtime;
- `examples/v49_ra_sact_synthetic_demo.py` — no biological data, end-to-end API example;
- `lightweight_tests/test_v49_ra_sact_lightweight.py` — isolated NumPy-only smoke tests;
- `.github/workflows/v49_ra_sact_lightweight_ci.yml` — dedicated minimal CI;
- `docs/V49_LIGHTWEIGHT_SOFTWARE_QUICKSTART_20261013.md` — reviewer quickstart.

Canonical lightweight CI:

- run: `38298339635`
- job: `114974811589`
- result: `success`

The successful job:

- installed only the minimal RA-SACT requirements plus pytest;
- compiled the frozen reference implementation;
- passed the NumPy-only smoke tests;
- ran the synthetic source-policy/unseen-target demo successfully.

An earlier lightweight run failed only because pytest auto-loaded the repository's legacy Torch-dependent `tests/conftest.py`; the lightweight tests were then isolated outside that legacy tree. No RA-SACT scientific code was changed by that packaging repair.

## 4. Scientific evidence readiness

The submission evidence remains frozen:

- JUN/bZIP: positive sequence-aware matched gain;
- MYO3 SH3: demonstrated negative transfer from always-on sequence use and exact protected fallback;
- cyclin/SCAPER: prospectively frozen independent fallback/protection confirmation;
- KRAS: explicitly retrospective cross-family fallback/protection stress test;
- BindingGYM, ATGL, pristine-KRAS qualification and stricter exact-construct cyclin failures preserved as negative/integrity evidence;
- protected original holdout remained sealed;
- no post-hoc tuning;
- no V50/V51 architecture search authorized.

## 5. Novelty assessment

Broad novelty claims are rejected. RA-SACT is **not** claimed to invent:

- few-shot protein-fitness prediction;
- DMS transfer;
- cross-protein transfer learning;
- sequence similarity as a transfer cue;
- source selection;
- mixture-of-experts/gating;
- negative-transfer avoidance;
- landscape prediction;
- ESM-2, GATv2 or other neural primitives.

The potentially distinctive contribution remains the complete operational combination:

1. one mutable object shared across sibling interaction contexts;
2. complete or matched-complete mutation landscapes for source contexts;
3. a wholly unseen target context;
4. a tiny target-specific calibration panel;
5. source-only testing of whether partner-sequence distance is a reliable landscape-transfer cue;
6. sequence-aware transfer admitted only when source evidence supports it and source-only inner validation prefers it;
7. exact fallback to the matched experimental-only predictor otherwise;
8. target evaluation outcomes excluded from gating and model selection.

Repeated exact-mechanism literature searches through 2026-10-13 found strong neighboring work in few-shot protein fitness, cross-protein DMS transfer, mutation-aware transfer, and epistasis/landscape prediction, but did not identify an exact collision for all eight elements above in one method/protocol.

That supports a **narrow potentially novel formulation/policy claim**, not a statement that worldwide novelty has been proven.

## 6. What remains before literal journal submission

No additional model coding or architecture search is required for the current V49 paper.

External/governance items still require real human information or judgment:

- final author list and affiliations;
- corresponding-author details;
- funding and conflict-of-interest declarations;
- CRediT contribution statement;
- independent human/domain-expert review of the narrow novelty claim;
- immutable final release/tag after those fields and the manuscript are frozen.

## Final conclusion

V49 RA-SACT now has a real executable implementation, exact historical-regression evidence, a NumPy-only reviewer path, reproducible figures/results, and a submission-facing manuscript package. It is research-ready as a computational methods artifact and publication-ready in the repository sense, subject to the human authorship/declaration and independent novelty-review steps above.
