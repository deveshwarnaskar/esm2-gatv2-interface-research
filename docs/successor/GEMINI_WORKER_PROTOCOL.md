# Gemini Worker Protocol for Antigravity

Gemini may be used as a coding worker, but not as the scientific decision-maker.

## Non-negotiable rules

1. Gemini does **not** decide novelty, architecture, datasets, claims, or evaluation endpoints.
2. Every task must be a bounded ticket with explicit allowed files, inputs, outputs and tests.
3. Work occurs on an isolated `worker/gemini-*` branch or worktree.
4. Gemini must not push directly to `main`, PR #5, PR #6, or the novelty concept branch.
5. No force-push, history rewrite, deletion of preserved results, or modification of the sealed holdout.
6. No dependency/version change unless the ticket explicitly permits it.
7. No silent fallback to synthetic data.
8. No change in scientific constants/protocols merely to make a test pass.
9. Every worker result must include:
   - diff summary;
   - commands run;
   - test output;
   - assumptions;
   - files changed;
   - known limitations.
10. A primary-agent review is required before cherry-picking or merging.

## First suitable worker task

A good first Gemini task is mechanical, not scientific:

> Implement an interventional ProteinMPNN evaluation harness that evaluates the exact same binder residues under binder-only, native-complex and matched-wrong-pose conditions, writes per-residue log probabilities and provenance, and includes deterministic unit tests.

Gemini must not invent the wrong-pose cohort, alter family splits, select poses based on model scores, or choose the statistical endpoint.

## Review checklist

Before accepting Gemini code:

- inspect every changed file;
- verify target-blind binder-only condition truly contains no target coordinates/features;
- verify native and wrong conditions use identical target/binder sequence labels and design masks;
- verify no native hidden binder tokens leak into conditional inputs;
- verify provenance hashes are recorded;
- run focused tests;
- run relevant regression tests;
- compare a tiny hand-checked example;
- only then cherry-pick.

Gemini is an implementation accelerator, not a source of scientific authority.
