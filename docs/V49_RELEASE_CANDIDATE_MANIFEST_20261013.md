# V49 RA-SACT release-candidate manifest — 2026-10-13

## Status

**Release candidate validated; not yet the immutable submitted release.**

This branch is the final non-human packaging checkpoint for frozen V49 RA-SACT. It is derived from submission-package head `ae6fd7936a096ec1d4afa17faba9a90e367560e3` and does not authorize any change to the scientific method, thresholds, candidate grids, folds, calibration budgets, datasets, metrics, or reported outcomes.

## Canonical scientific implementation

- `src/v49_ra_sact_reference.py`
- minimal runtime: Python 3.10+ and NumPy 1.26+
- minimal dependency file: `requirements-ra-sact.txt`
- isolated smoke tests: `lightweight_tests/test_v49_ra_sact_lightweight.py`
- synthetic end-to-end example: `examples/v49_ra_sact_synthetic_demo.py`
- exact historical-equivalence tests: `tests/test_v49_ra_sact_reference.py`

The reference implementation contains the frozen ACST family, frozen SACT family, source-only Mantel reliability gate, source-only expert selection, source-policy fitting API, and unseen-target prediction API. It does not require target evaluation labels.

## Scientific freeze

Frozen V49 evidence remains:

- JUN/bZIP: RA-SACT `0.6309003079` vs ACST `0.6152611202`, delta `+0.0156391877`, paired 95% CI `[+0.0081278630,+0.0239528341]`.
- MYO3 SH3: RA-SACT equals experimental-only fallback exactly at `0.7661099865`; always-on SACT `0.7587466262`, delta `-0.0073633603`, 95% CI `[-0.0116776316,-0.0031207827]`.
- prospective cyclin/SCAPER: source-only gate ineligible; RA-SACT = ACST `0.8579108844`; rejected SACT `0.7843338153`.
- retrospective KRAS stress test: RA-SACT = ACST `0.7301910344` in all six held-out-partner folds; no statistically reliable suppressed sequence benefit.
- all ten frozen R1 integrity checks pass.
- original protected final holdout remains sealed.
- no post-hoc V49 tuning is authorized.
- no V50/V51 architecture search is authorized by this release candidate.

## Submission package

The release candidate inherits the reconciled manuscript/evidence package, including:

- venue-specific Bioinformatics Advances manuscript;
- venue-specific cover letter;
- systematic novelty review and reference verification;
- evidence table and submission tables;
- limitations and claim-boundary documents;
- data/code/computational-resource statements;
- publication figures and reproducible renderer;
- lightweight reviewer quickstart;
- RA-SACT-first top-level README;
- human novelty/author sign-off packet;
- post-RC release-finalization checklist.

## Release-candidate CI — PASS

Workflow: `.github/workflows/v49_submission_rc_ci.yml`

**Tested executable commit:** `7e60a1a725c3bc09c06e06eb644a323f3d93a6d0`  
**Workflow run:** `38364135241`

All three required gates completed successfully:

1. **lightweight** — job `115185090391`: minimal NumPy-only dependency install, reference-module compilation, isolated smoke tests, and synthetic end-to-end API demo — **SUCCESS**.
2. **exact-regression** — job `115185090111`: exact V25/V36/V49 historical regression suite against archived behavior — **SUCCESS**.
3. **figures** — job `115185090503`: fresh rendering of the frozen submission figures from committed aggregate evidence — **SUCCESS**.

The workflow is path-scoped to executable/runtime/test/figure files. Documentation-only commits after the tested executable commit do not change the tested scientific software state and do not trigger redundant heavy regression runs.

## Novelty status

The current defensible claim is narrow:

> RA-SACT studies low-shot sibling-context mutation-landscape completion in which matched source landscapes are available for related contexts and a previously unseen target context provides only a small calibration panel. Source-only evidence determines whether partner-sequence information is reliable enough to admit; otherwise the method returns the matched experimental-only calibrated-transfer predictor exactly.

The project does **not** claim invention of few-shot protein-fitness prediction, DMS transfer, collaborative filtering, sequence similarity, KNN, ridge regression, generic gating, mixture-of-experts, target-aware source selection, or negative-transfer avoidance.

Repository and fresh literature audits have not identified an exact full-formulation collision. That is supportive evidence for narrow novelty, not proof of worldwide novelty.

## Remaining human-only / governance blockers

The immutable release/tag and journal submission remain blocked only by items that must be supplied, validated, or authorized by real people:

1. independent human/domain-expert review of the narrow novelty claim;
2. final author list and affiliations;
3. corresponding-author contact;
4. funding statement;
5. conflict-of-interest declaration;
6. CRediT contribution statement;
7. author approval of the final manuscript and AI-use disclosure;
8. authorization of the repository software license;
9. final `CITATION.cff` after the approved author list and release metadata are known.

After those items are confirmed, freeze the exact approved text and create the immutable submission release/tag. Do not modify V49 scientific choices during that step. The exact human-facing sequence is recorded in `docs/V49_RELEASE_FINALIZATION_CHECKLIST_20261013.md`.
