# Parallel engine handoff — 6 October 2026

Paste the following task into the other engine. Its work is isolated from the successor branch and must not alter PR #5/#6.

```text
You are a research assistant on the repository deveshwarnaskar/esm2-gatv2-interface-research. Your ONLY assignment is a score-blind audit of INDEPENDENT BINDER DATA and PHYSICAL WRONG-POSE SOURCES. Another agent is handling architecture, equations, and the GATv2/ESM-2 papers. Do not duplicate or modify that work.

START HERE:
1. Fetch the repository. Verify that commit 1bdbe064038ba3f8823cda64a8a155fd3125fa01 exists. Create your OWN branch named research/independent-binder-data-audit-20261006 from that commit. If it already exists, use a unique suffix and report it. Never push to PR #5, PR #6, main, or research/counterfactual-interface-contribution-20261004.
2. Read docs/DOCKGROUND_SUCCESSOR_MECHANISM_SPLIT_20261005.md, docs/SUCCESSOR_MECHANISM_PILOT_CONFIG_20261005.md, docs/SECOND_COLLISION_AUDIT_V0_20261005.md, docs/ATTACHED_NOVELTY_REPORT_RAPID_DECISION_20261005.md, and the READMEs in results/successor_compute_eligibility_20261005 and results/successor_pilot_cache_20261005. Record the exact frozen 20 train complexes, 7 development complexes in 6 family components, 447 positions, and the fact that NO successor training has happened. Do not edit these files.

TASK (read-only discovery plus one new report):
3. Find up to THREE primary/official sources that could supply genuinely independent native target-binder complexes plus physically plausible alternative target poses. Consider PINDER, experimentally resolved antibody-antigen or engineered miniprotein binder complexes, and an independent docking/decoy benchmark. For each, provide the exact official URL/paper, what the examples are, whether binders are experimentally validated, whether the target sequence/3-D structure and binder backbone exist, whether alternative poses are bundled or must be generated, license/access limits, and approximate dataset size ONLY if a source directly verifies it. Distinguish generic protein-protein interactions from designed binders.
4. For each source, state what must be checked BEFORE use: overlap against all historical train/validation/final records, PR #6 post-release/future cohorts and 26 Dockground components; family/domain homology on BOTH chains including short domains; publication/release date; native/wrong-pose physical plausibility; chain/residue mapping; full N/CA/C/O coverage; and any experimental affinity labels. You may inspect public metadata or download only a small sample. Do not use a model to score candidates and do not change a split.
5. Make an explicit table with columns: source, native complex, binder-specific, wrong poses, independent decoy mechanism, family screening feasible, access/license, sample evidence, unresolved blocker, verdict READY/CONDITIONAL/NOT READY. If the source does not document a field, write UNKNOWN. Do not invent counts, homology clearance, physical realism, affinity or test results.
6. Write ONLY docs/INDEPENDENT_BINDER_DATA_FEASIBILITY_20261006.md on your separate branch. Include source links, precise evidence, a score-blind selection procedure, a small next-step extraction command if reproducible, and a decision about the fastest defensible independent confirmation. Keep the original final holdout sealed and historically exposed validation out of model selection.
7. Run only document/link or small sample integrity checks you actually can; report exact commands and results. Commit and push your separate branch. Do NOT open or merge a PR, launch GitHub Actions, train models, change architecture, or claim novelty.

RETURN TO ME:
- branch name and commit SHA/link;
- the report link;
- one-paragraph recommendation and blockers;
- exact checks run;
- if blocked, say so plainly and preserve negative findings.

Important: avoid pushing large PDB archives/checkpoints, avoid touching any other agent's branch, and do not silently substitute an easier dataset if binder-specific examples are unavailable.
```
