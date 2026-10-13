# V49 RA-SACT human sign-off packet — 2026-10-13

## Purpose

This document is the final external-review checklist for frozen V49 RA-SACT. It is intentionally short and decision-focused so a protein-ML / computational-biology reviewer can evaluate the narrow novelty claim without reopening model development.

## Claim to review

> RA-SACT studies a low-shot sibling-context mutation-landscape-completion regime in which complete or matched-complete response landscapes are available for related source contexts while a previously unseen target context provides only a small calibration panel. The method uses source-only evidence to decide whether partner-sequence similarity is a reliable transfer cue and admits the sequence-aware expert only when both the source-only reliability test and source-only predictive comparison support it; otherwise it returns the matched experimental-only predictor exactly.

This is **not** a claim that few-shot protein-fitness prediction, DMS transfer, sequence similarity, gating, source selection, collaborative filtering, or negative-transfer avoidance are individually new.

## Evidence the reviewer should inspect

1. `docs/V49_SYSTEMATIC_NOVELTY_REVIEW_20261012.md`
2. `docs/V49_REFERENCE_VERIFICATION_20261012.md`
3. `docs/V49_PAPER_CLAIM_BOUNDARY.md`
4. `docs/V49_SUBMISSION_SNAPSHOT_20261012.md`
5. `docs/V49_EVIDENCE_TABLE.md`
6. `docs/V49_MANUSCRIPT_BIOINFORMATICS_ADVANCES_20261012.md`
7. `src/v49_ra_sact_reference.py`
8. `tests/test_v49_ra_sact_reference.py`

## Specific prior-art questions

The reviewer should answer these questions independently:

- Is there published work with the same fixed mutable object measured across sibling interaction contexts, followed by prediction in a newly unseen interaction context from a tiny calibration panel?
- Is there prior work where partner/context sequence similarity is admitted only after a **source-only** sequence-distance versus landscape-distance reliability test?
- Is there prior work combining that reliability test with source-only predictive comparison and **exact fallback** to the matched experimental-only predictor when sequence transfer is unsupported?
- Does any close prior method use target outer/evaluation outcomes for selection in a way that makes its setting materially different from RA-SACT's strict outer-score isolation?
- Are ProteinNPT, METALIC, PRIMO, FSFP, multi-source DMS transfer, SynFit, collaborative-filtering methods, source-selection methods, or generic transfer-gating methods closer than the manuscript currently acknowledges?
- Is the manuscript's novelty wording appropriately narrow and free of "first-ever" overclaiming?

## Scientific-integrity questions

The reviewer should also verify that the manuscript accurately reports:

- positive sequence-aware gain is concentrated in JUN/bZIP;
- SH3 provides negative-transfer/protection evidence;
- cyclin/SCAPER is prospective fallback/protection confirmation, not a second positive sequence-gain example;
- cyclin uses a motif-level mutable object and preregistered canonical full-length partner sequences rather than exact truncated assay constructs;
- KRAS is retrospective stress-test evidence, not pristine prospective validation;
- the protected final holdout remained sealed;
- no V49 threshold/grid/fold/budget was tuned after observing outer results.

## Sign-off outcomes

A reviewer should choose exactly one outcome:

### A — Sign off as written

The narrow claim is defensible, the closest prior art is represented fairly, and no exact full-formulation collision was identified.

### B — Sign off with wording changes only

The method remains potentially distinctive, but specific novelty sentences or prior-art comparisons should be revised. Wording changes must not alter the frozen method or scientific results.

### C — Exact collision identified

The reviewer identifies a specific prior publication that materially instantiates the same full access regime and operational policy. Record the citation and the exact overlapping mechanism before any submission decision.

## Reviewer record

- reviewer name:
- expertise / affiliation:
- date:
- outcome: A / B / C
- citations or comments:
- signature / written confirmation:

## Author confirmation required after expert review

Before the immutable release/tag is created, the submitting author(s) must confirm:

- final author names and order;
- affiliations;
- corresponding-author email;
- funding statement;
- conflict-of-interest declaration;
- CRediT contributions;
- approval of the manuscript, figures, data/code statements, and AI-use disclosure.

No human sign-off should be inferred or generated automatically from this template.
