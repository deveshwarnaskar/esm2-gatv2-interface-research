# External binder source gate V4 — 2026-10-06

Status: **PROSPECTIVE V4 EXPANSION FROZEN BEFORE FAMILY SCREEN. NOVELTY CLAIM: NONE.**

V3 preserved three clean non-immunoglobulin designed-binder family components (`7N3T`, `9HAC`, `9HAD`) but failed its >=5-family gate. V4 does not reopen any V3 exclusion or alter the protected homology rule. It locks those three clean components and adds exactly five newly identified official RCSB target-binder complexes, chosen before any project-family result is inspected for them.

## Locked V3 clean components

`7N3T`, `9HAC`, `9HAD`. Their V3 family-screen status and hashes remain authoritative; they are not reselected by model performance.

## Frozen V4 additions

Official RCSB entries whose deposited titles/COMPND records explicitly identify a de novo/designed non-immunoglobulin binder and protein target:

- `9S83`: de novo designed binder JUBO4 / LEDGF PWWP domain.
- `43NO`: de novo-designed VEGFA binder / VEGFA.
- `23WU`: de novo designed binder #313-604 / monomeric SOD1.
- `8ZNL`: PD-L1 de novo binder / PD-L1.
- `9MF4`: de novo designed CSPG67 minibinder / Clostridioides difficile Toxin B.

Exact RCSB PDB bytes, SHA256, source-declared chain options, selected contacting copy, sequences and atom completeness are frozen in `results/external_binder_source_v4_20261006/source_inventory.json`.

## Source-level chain rule

For duplicated crystallographic copies, enumerate only the source-declared binder and target chains. Select the binder/target copy with the greatest count of interchain heavy-atom pairs within 5 A; ties are lexicographic. This is score-blind structural bookkeeping. Every selected target and binder residue must contain N/CA/C/O and at least one native 5 A interchain contact must exist.

## Family/domain gate

Use exactly the V1/V2/V3 protected-anchor relation on every binder and every target chain: local BLOSUM62; gap open -10; extension -0.5; whole-chain >=30% identity with >=80% coverage of both chains; or embedded-domain >=40% identity across >=40 aligned residues with >=80% shorter and >=40% longer coverage; 0.40 length-ratio prefilter. Historical validation/final records remain exclusion anchors only.

V4 candidate components are the three locked V3 clean components plus any clean V4 additions, with transitive linkage recomputed across the union. **Pass threshold remains >=5 clean transitive binder-specific family components.** No threshold change or favorable backfill is allowed after the screen.

If V4 passes, freeze one independent docking/pose protocol before generating any new G- coordinates. If it fails, preserve the negative result and do not score baselines on the underpowered cohort.
