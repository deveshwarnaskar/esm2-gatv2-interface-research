# External binder source gate V3 — 2026-10-06

Status: **PROSPECTIVE NON-IMMUNOGLOBULIN SOURCE GATE FROZEN BEFORE FAMILY SCREEN. NOVELTY CLAIM: NONE.**

V1 (CAPRI T050 + bounded SAbDab2) failed the physical/family gates. V2 (Pierce + DeepRank-Ab) failed the preregistered >=5 clean-family gate because antibody/framework/domain homology collapsed almost all candidates into protected project families. V3 therefore changes the *source population only*, not the protected anchors or homology thresholds.

## Frozen source population

Use exactly the experimentally resolved non-immunoglobulin designed-binder complexes below, all from primary publications and RCSB coordinates. No record may be added after family results are seen.

- Cao et al., Nature 2022, DOI `10.1038/s41586-022-04654-9`: `7N1J`, `7N3T`, `7OPB`, `7RDH`.
- BindCraft, Nature 2025, DOI `10.1038/s41586-025-09429-6`: `9HAC`, `9HAD`, `9HAE`. `9HAF` is a second crystal form of the same DerF7_b2/Der f 7 pair and is not counted as an independent record.
- β-pairing targeted RFdiffusion, Nature Communications 2025, DOI `10.1038/s41467-025-67866-3`: `9H71`, `9BK6`.

`7N1K` and `7S5B` are unbound binder structures and are excluded at source definition. The nine retained records are experimentally determined target-binder complexes. Their exact downloaded PDB bytes, SHA256 hashes, chain choices and atom-completeness results are frozen in `results/external_binder_source_v3_20261006/source_inventory.json`.

## Duplicate-copy chain selection

Crystal asymmetric units contain duplicated biological copies. Before any family or model score, the source script enumerates only source-declared target/binder chain options and selects the target-group/binder-chain pair with the greatest number of interchain heavy-atom pairs within 5 A; ties are lexicographic. This rule chooses a contacting crystallographic copy and does not use a sequence-model output.

Every selected binder and target residue must have N/CA/C/O. A record with missing declared chains, zero native 5 A contact, noncanonical sequence or incomplete backbone is rejected and retained in the manifest.

## Family/domain gate

Use the **unchanged** protected-anchor relation used by V1/V2:
- local BLOSUM62, gap-open -10, gap-extension -0.5;
- whole-chain hit: >=30% identity with >=80% coverage of both sequences;
- embedded-domain hit: >=40% identity across >=40 aligned residues, >=80% shorter-sequence coverage and >=40% longer-sequence coverage;
- length-ratio prefilter 0.40;
- compare every binder and every target chain separately;
- transitive links through either partner sequence define one candidate family component.

Anchors remain historical train/validation/final records, the locked post-release cohort, the scored future cohort, and all 26 clean Dockground components. Historical validation/final records are exclusion anchors only; they are never scored for model selection.

**Pass threshold frozen now:** at least **five** anchor-clean transitive binder-specific family components. Fewer than five closes V3 before pose generation or baseline scoring. Thresholds are not relaxed after seeing the result.

## Next gate if family screen passes

Freeze one independent rigid-body docking protocol before generating any alternative pose. The pose gate must hold target sequence, binder sequence/backbone and design positions fixed; require complete N/CA/C/O, no severe clashes, a geometrically distinct pose, and retained target contact at the same native interface design positions. No-contact poses remain G0 controls, not competing G- endpoints.

No baseline or successor scoring is authorized by this source gate alone.
