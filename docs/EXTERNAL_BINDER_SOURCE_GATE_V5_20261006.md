# External binder source gate V5 — deterministic RCSB query freeze — 2026-10-06

Status: **QUERY AND SOURCE FILTER FROZEN BEFORE FAMILY SCREEN. NOVELTY CLAIM: NONE.**

V4 ended with four clean non-immunoglobulin designed-binder family components (`7N3T`, `9HAC`, `9HAD`, `9S83`), one short of the unchanged >=5-family gate. V5 does not reopen any V1–V4 exclusion or weaken any protected-anchor threshold. Instead it replaces case-by-case source discovery with one deterministic official RCSB query, frozen before project-family results are inspected for the new records.

## Official query population

On 2026-10-06, query the RCSB Search API `full_text` service for the exact value `de novo designed binder`, `return_type=entry`, experimental results, with one 1000-row page. The frozen response contains **92 entries**. Exact request, ordered identifiers and raw response hashes are in `results/external_binder_source_v5_query_20261006/query_freeze.json` and `raw_response.json`.

No entry may be added to V5 after its family-screen outcome is known. Entries already evaluated as V3/V4 source cases are retained in the query ledger but are not counted as new additions; the four locked V4-clean components carry forward separately.

## Source-level eligibility, frozen before metadata/coordinate filtering

For each query entry using official RCSB entry/polymer metadata and experimental coordinates only:

1. Release date must be on or before 2026-10-06 and the entry must be experimentally determined.
2. There must be at least two protein polymer entities.
3. Exactly one protein polymer entity must have an official description containing `binder`, `minibinder`, or `binding protein` (case-insensitive) while containing none of `antibody`, `immunoglobulin`, `nanobody`, `VHH`, `Fab`, or `scFv`.
4. The binder canonical sequence length must be 35–200 residues. At least one other non-binder protein entity of >=40 residues must be present as target context.
5. Entries whose only protein entities are binder-like/self-assembly entities fail the target-context rule. Every non-binder protein entity is conservatively retained for the subsequent both-chain/domain screen; this may over-exclude but cannot create a false family clearance by dropping an extra protein chain.
6. Download the official coordinate file. All residues in the selected binder chain and all protein target chains used for family screening must have canonical amino-acid identities; source-level eligibility additionally requires complete binder N/CA/C/O and at least one <=5 A binder–target heavy-atom contact. Missing/ambiguous coordinate mappings are rejected, not guessed.
7. When an entity has duplicate crystallographic chain copies, choose the binder auth chain with greatest total <=5 A heavy-atom contact to non-binder protein chains; ties are lexicographic. This is structural bookkeeping only and reads no sequence-model output.

Previously reviewed source IDs are excluded from *new-addition counting* by provenance, not by family score. All source rejections and reasons are frozen.

## Family/domain gate

Carry forward the four locked V4 clean components. Screen every chain/sequence of every new source-eligible V5 record against the unchanged 1,028-sequence protected-anchor relation: local BLOSUM62, gap open -10, extension -0.5; whole-chain >=30% identity with >=80% bilateral coverage; or embedded-domain >=40% identity across >=40 aligned residues with >=80% shorter and >=40% longer coverage; length-ratio prefilter 0.40. Historical validation/final data remain exclusion anchors only.

Recompute transitive family components across the four locked V4 records plus clean V5 additions. **The pass threshold remains >=5 clean binder-specific components.** If V5 passes, freeze a separate pose-generation gate before generating any candidate wrong pose. If V5 fails, preserve the negative result and do not score baselines on the underpowered cohort.
