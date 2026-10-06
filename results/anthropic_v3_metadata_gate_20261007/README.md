# Anthropic V3 score-blind metadata gate result — 2026-10-07

Protocol: [metadata/endpoint freeze](../../docs/ANTHROPIC_BINDER_V3_METADATA_ENDPOINT_FREEZE_20261007.md) committed before any case-level result. Code: `scripts/anthropic_v3_metadata_screen.py`. [GitHub Actions run 37526633789](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/37526633789) at head `b64c035d365f3b075868b7a5d08138eba8a7be0a`, completed **successfully**. Artifact ID `11442487430`, ZIP SHA-256 `1f36ae5ebcb2d51fa9d612e23aec7285bb6cfbb34dd8e351d0f3b193479ec26d`. Its canonical JSON is `coverage.json` in this directory, committed at `ab88a22ca374dcd98676615906eacc422e71119c`. Source 33 MB archive verified SHA-256 `bb7d45f9957bee70e715191566577d59e69363e42f18981aa96468b4b6547dec`.

## Exact coverage (not model performance)

- 1,440 designs indexed; 1,254 measured on Twist.
- 719 same-design human assay + mouse ortholog antigen; 599 of these also have cynomolgus ortholog antigen. These counts are **assay coverage**, not binder hits or a validated Kd contrast. Six target labels have both mouse/cynomolgus coverage (EGFR, IL-7Ra, PD-L1, TNFa, TREM2, TrkA), and two have mouse-only coverage (15-PGDH, VEGF-A); per-target counts are in the JSON.
- 444 pairs-or-larger design lineage groups with a shared first-step `ancestor_design_id` and >1 distinct sequence, covering 990 designs. **Lineage does not prove identical N/CA/C/O binder coordinates, identical relative target pose, or controlled design positions.**
- Zero first-step lineage missing. No binding outcome, `binder_final`, kinetic Kd, design-model confidence, per-record sequence, or holdout score was inspected. Local synthetic-schema smoke test verified joins and aggregate counting; the full Actions run also passed its source checksum and 1,440-row assertions.

## Decision

C1 ortholog specificity is *metadata-feasible*, pending assay QC, target construct mapping and both-chain/domain family exclusion. C2 fixed-backbone sequence design is **not yet feasible** until a separately frozen structure-coordinate audit shows real same-backbone/pose groups and identifies design masks. Neither establishes IQDI two-way mutation interaction data. The next bounded action is a score-blind native-design-model coordinate audit on a deterministic small selection of lineage groups. Preserve every selected pair and rejection, and do not use source hit labels for pair selection.

**FACTS:** counts above. **FAILURES:** no physical C2 or target-allele sequence utility result yet. **HYPOTHESES:** some lineages may retain fixed backbone/pose. **NOVELTY:** NONE.
