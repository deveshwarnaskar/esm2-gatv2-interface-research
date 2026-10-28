# RA-SACT V49 — low-shot sibling-context mutation-landscape completion


> **Repository navigation (28 Oct 2026): two distinct research tracks.** This README documents **V49 RA-SACT**, a separate assay-conditioned mutation-landscape transfer project. Newer **V65–V74 antibody inverse-folding / frozen ProteinMPNN-CMLM + ESM-2 + trained GATv2-style adapter** experiments are **exploratory** and are **not components of V49**. For their current architecture, exact validation numbers, negative experiments, locked family-heldout replication, final-test nonaccess, prior-art limits, and reproducibility links, start with **[V65–V74 Research Index](docs/V65_V74_RESEARCH_INDEX_20261028.md)**. The V65–V74 branch chain remains in draft PRs #26–#35; no V65–V74 paper-ready or de novo-binding claim is established.


**Current status: frozen publication candidate.**

This repository records the research path that culminated in **V49 RA-SACT (Regime-Adaptive Sequence-Calibrated Transfer)**. Earlier ESM-2/GATv2, structural, and other neural experiments are preserved as research history, but they are **not components of the validated final V49 method**.

RA-SACT is a lightweight, non-parametric transfer policy for a narrow setting: matched mutation-response landscapes are available for related source contexts, a previously unseen target context provides only a small calibration panel, and the remaining target landscape must be ranked without using target evaluation outcomes for model selection. A source-only reliability test determines whether partner-sequence information is safe to admit. If not, RA-SACT returns the matched experimental-only ACST prediction exactly.

For a **from-zero GitHub and Python code reading tutorial** of the separate V65–V74 antibody inverse-folding track, see [the beginner walkthrough](docs/BEGINNER_CODE_WALKTHROUGH_V65_V74.md).

## Start here

1. [`docs/V49_FINAL_ARCHITECTURE.md`](docs/V49_FINAL_ARCHITECTURE.md) — frozen method and data flow.
2. [`src/v49_ra_sact_reference.py`](src/v49_ra_sact_reference.py) — canonical dataset-agnostic implementation.
3. [`docs/V49_LIGHTWEIGHT_SOFTWARE_QUICKSTART_20261013.md`](docs/V49_LIGHTWEIGHT_SOFTWARE_QUICKSTART_20261013.md) — NumPy-only setup and reviewer commands.
4. [`docs/V49_SUBMISSION_SNAPSHOT_20261012.md`](docs/V49_SUBMISSION_SNAPSHOT_20261012.md) — reconciled quantitative evidence and provenance.
5. [`docs/V49_SYSTEMATIC_NOVELTY_REVIEW_20261012.md`](docs/V49_SYSTEMATIC_NOVELTY_REVIEW_20261012.md) — narrow prior-art review and claim boundary.
6. [`docs/V49_MANUSCRIPT_BIOINFORMATICS_ADVANCES_20261012.md`](docs/V49_MANUSCRIPT_BIOINFORMATICS_ADVANCES_20261012.md) — venue-specific manuscript draft.
7. [`docs/V49_RELEASE_CANDIDATE_MANIFEST_20261013.md`](docs/V49_RELEASE_CANDIDATE_MANIFEST_20261013.md) — final non-human release-candidate bookkeeping.
8. [`docs/V49_HUMAN_SIGNOFF_PACKET_20261013.md`](docs/V49_HUMAN_SIGNOFF_PACKET_20261013.md) — external novelty/author sign-off checklist.

## Minimal software path

Final RA-SACT does **not** require Torch, fair-esm, GATv2, RFdiffusion, ProteinMPNN, or a GPU.

Requirements:

- Python 3.10+
- NumPy 1.26+

```bash
python -m venv .venv
# Linux/macOS
source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1

python -m pip install --upgrade pip
python -m pip install -r requirements-ra-sact.txt
PYTHONPATH=src python examples/v49_ra_sact_synthetic_demo.py
```

Run the isolated lightweight tests:

```bash
python -m pip install 'pytest>=8'
PYTHONPATH=src python -m pytest -q lightweight_tests/test_v49_ra_sact_lightweight.py
```

The stronger historical-equivalence suite is:

```bash
python -m pytest -q tests/test_v49_ra_sact_reference.py
```

That suite regression-checks the compact implementation against archived V25/V36/V49 behavior for sequence distances, ACST predictions, SACT predictions, the source-only Mantel gate, candidate selection, and the final outer prediction.

## Frozen evidence summary

- **JUN/bZIP:** RA-SACT macro Spearman `0.6309003079` vs ACST `0.6152611202`; delta `+0.0156391877`; paired 95% CI `[+0.0081278630,+0.0239528341]`.
- **MYO3 SH3:** RA-SACT equals the experimental-only fallback exactly at `0.7661099865`; always-on SACT is worse at `0.7587466262`.
- **Cyclin/SCAPER:** prospectively frozen independent fallback/protection confirmation; RA-SACT = ACST `0.8579108844`, rejected SACT `0.7843338153`.
- **KRAS:** retrospective six-partner stress test; RA-SACT = ACST `0.7301910344` with conservative rejection in all folds.
- all ten frozen V49 integrity checks pass;
- no post-hoc V49 tuning is authorized;
- the protected final holdout remains sealed.

See [`docs/V49_EVIDENCE_TABLE.md`](docs/V49_EVIDENCE_TABLE.md) for the full hierarchy, caveats, negative checkpoints, and provenance.

## Novelty boundary

RA-SACT does **not** claim invention of few-shot protein-fitness prediction, DMS transfer, collaborative filtering, sequence similarity, KNN, ridge regression, generic gating, mixture-of-experts, target-aware source selection, or negative-transfer avoidance.

The potentially distinctive contribution is the complete operational combination: sibling-context measured landscapes, a wholly unseen target context with tiny calibration, a source-only test of whether partner sequence is a reliable transfer cue, source-only predictive comparison, exact fallback to the matched experimental-only predictor when unsupported, and strict isolation of target outer outcomes from routing/model selection.

Repository and fresh literature audits have not identified an exact full-formulation collision. That supports a **narrow publication claim**; it does not prove worldwide novelty.

## Submission state

The architecture/science is frozen. Manuscript, figures, tables, reproducibility records, reference verification, venue selection, and software packaging are complete at release-candidate level.

Remaining external steps before an immutable submission release:

1. independent human/domain-expert sign-off on the narrow novelty review;
2. real author names/order, affiliations, corresponding-author contact, funding, conflicts, and CRediT contributions;
3. author approval of the final manuscript and AI-use disclosure;
4. creation of the immutable release/tag after those confirmations.

These steps must not be used to retune V49 or reopen sealed evaluation data.

## Legacy research history

The repository contains extensive earlier ESM-2/GATv2, structural, calibration, and successor experiments. They are retained for provenance and negative-result integrity. Documents such as `ARCHITECTURE.md`, older `docs/VALIDATION.md`, and `src/interface_esm/` describe those historical stages rather than the validated V49 core.
