# CAPRI binder candidate source gate — 6 October 2026

**Status:** metadata queue frozen, no family clearance, no pose eligibility, no model scores. This is a source acquisition checkpoint, not evidence for a model or novelty claim.

The [official CAPRI scoreset v2022](https://scoreset.org/) lists 96 targets and source-submitted docking models. Its [download page](https://scoreset.org/index.php?download) exposes the [metadata JSON](https://scoreset.org/scoreset.json), a 15 KB information archive, 23 MB target archive, and separate larger model archives. We retrieved the raw JSON on 6 October 2026: **119,938 bytes; SHA256 `8181735d759aedd687282015173479a0b7c225090845bc98905239915e58602e`**. The exact source fields and all ten queued records are frozen in [the machine-readable manifest](../02_data/capri_binder_candidate_queue_20261006.json).

The score-blind query includes **all** source entries whose `interaction_type` is `antigen/antibody`, `nanobody binding`, or `artificial binding`: 10 target records, with 17,159 reported decoy entries in aggregate. Four are explicitly labeled antibody or nanobody interactions (T050, T123, T124, T165), though T050 is actually a designed HB36.3 binder according to the source description. Six are labeled artificial binding; some are designed assemblies rather than target-specific binders and must not be treated as proof of binder semantics. This inclusive metadata queue avoids choosing easy targets after inspecting predictions.

| Candidate groups | Source records | Immediate issue |
|---|---|---|
| Designed influenza HA binder | T050 / 3R2X | Confirm ligand chain, full backbone, historical overlap |
| Nanobody against PorM | T123 / 6EY0, T124 / 6EY6 | Same target protein; T124 ligand range equals target range in metadata, so verify coordinates |
| Antibody against VZV gB | T165 / 6VN1 | Confirm which chain is designable and whether antibody is split |
| Designed eGFP binders | T096 / 4XL5, T097 / 4XVP | Same antigen; two records do not create two independent target families |
| Other artificial binding | T042, T053, T054, T088 | Assembly/self interaction or ambiguous binder semantics; coordinate review required |

**Next gates, before any scoring:**

1. Obtain the small official Info/Targets archives and a bounded set of corresponding decoys, preserving exact bytes, checksums and chain mapping. Verify source decoy classifications, complete backbone atom coverage, residue alignment and which partner is binder.
2. Screen **both chains**, including domains and sequence-family transitive components, against historical training, original validation/final *IDs as exclusion anchors only*, PR #6 and the 26 frozen Dockground components. Preserve every exclusion. These ten records are not yet independent examples.
3. Predeclare geometry/contact gate and deterministic decoy choice without looking at baseline outputs. A decoy whose target no longer contacts the same binder design positions belongs to a dissociation diagnostic, not the matched competing-pose endpoint.
4. Only after these gates, run identical-position binder-only and complex-aware official ProteinMPNN and feasible released baselines, with family-clustered intervals. Keep binder-specific and generic PPI claims separate.

This small source-derived lead can accelerate the feasibility check. Even if all ten source records pass, repeated antigens and related designed-binder families limit independent-family power; that fact must be reported rather than hidden.
