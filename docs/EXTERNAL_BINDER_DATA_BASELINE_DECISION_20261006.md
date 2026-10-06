# External binder data/baseline engine decision — 2026-10-06

Status: **NEGATIVE DATA GATE; GATE C NOT AUTHORIZED. NOVELTY CLAIM: NONE.**

This document closes the current frozen external-data attempt defined by `docs/LONG_RUNNING_DATA_BASELINE_ENGINE_HANDOFF_20261006.md`. It does not define an architecture, train a CIGAT/successor model, score the original validation/final holdout, or claim experimental binding.

## Frozen branch and protected evidence

The branch is `research/independent-binder-baselines-20261006`, created from checkpoint `e59d4ee4e6f69bbc7008f418fcd4654eb71556d4`. PR #5, PR #6, `main`, and `research/counterfactual-interface-contribution-20261004` were not modified or merged.

The original V0 negative remains preserved: 393/447 frozen design positions have no wrong-pose target edge, so V0 is not repaired or subset-selected for a competing-pose sequence-design claim.

## Gate A — source and family screening

Official CAPRI Scoreset v2022 metadata was pinned at `https://scoreset.org/scoreset.json` (119,938 bytes; SHA256 `8181735d759aedd687282015173479a0b7c225090845bc98905239915e58602e`). The frozen binder/artificial-binding source queue contains 10 records and 17,159 reported source decoys. Official Info/Targets archives were separately hashed and native chain maps/backbone completeness were audited.

The bounded SAbDab2 source snapshot queried SD-H + protein-antigen complexes and reported 1,364 matches. Exactly the first 64 records under the frozen query/order were inspected; 19 passed source-level mapping/sequence rules and 45 source-level rejections were preserved. The immutable SAbDab2 reference release recorded for provenance is Zenodo record 22019991, version 0.2.0, CC-BY-4.0.

The frozen both-chain whole-sequence/domain screen then evaluated 29 source candidates (10 CAPRI + 19 SAbDab2) against historical train/validation/final exclusion anchors, post-release/PR #6-related cohorts, and all 26 clean Dockground family components. It performed 46,260 candidate-anchor pair checks and 34,196 alignments after the length-ratio prefilter. The 29 records formed five transitive candidate components. Two anchor-tainted components contained 26 records. Three components/records remained sequence-family clean: CAPRI T050, CAPRI T088, and CAPRI T124.

Only **T050 / 3R2X** is both family-clean and source-described as binder-specific. T088 is a designed/synthetic self-assembly, not a binder-specific target example. T124 has unresolved source binder mapping and is blocked. **Zero bounded SAbDab2 records remain family-clean under the frozen project homology relation.** No threshold was relaxed after this result.

## Gate B — prospective same-backbone competing pose

T050 was therefore the sole eligible binder-specific family lead. Before the archive-wide geometry scan, `docs/EXTERNAL_T050_POSE_GATE_20261006.md` froze sequence-mapping, rigid source-pose transfer, design-position, contact-retention, interface-burden, clash, distinctness and deterministic selection rules. The source-derived control keeps the native target and binder sequences/backbones fixed and changes only relative pose.

The official T050 predictor archive (`P-T050.1.pdb.gz`) is 27,578,352 bytes with SHA256 `c158b2cf09628c8189f09398366e4f8663cd1797c5efc08d4b629666992f980f`; its CSV SHA256 is `7b5f75e246433f1b7bbddb55177b14ba4595fb085a8f45e325ec9d572814a160`. All 357 predictor models were screened without sequence-model outputs.

The native endpoint has 12 frozen binder design positions, 27 target-binder C-alpha edges at 8 A, and 49 heavy-atom residue-pair contacts at 5 A. Of 357 source models, 308 reached C-alpha geometry evaluation; only 10 retained C-alpha target contact at all 12 frozen design positions. Four of those failed the frozen 0.5x-2.0x C-alpha interface-burden gate, leaving six for heavy-atom checks. **All six failed the severe-clash gate (<2.2 A); one also failed the >=80% heavy-contact-retention gate.** No source-derived model passed every frozen gate. `eligible_models=[]`; `primary_model_serial=null`.

The deterministic 50 A G0 translation correctly produces zero target C-alpha edges at the design positions. It remains a dissociation/no-contact control and is not substituted for the missing competing-pose endpoint.

The full per-model audit was rerun byte-identically (SHA256 `637b3817b985d1d2592308a62843c0b671ac99f27a241d8d347d1d5d53691dd3`). Negative cases are retained rather than rescued post hoc.

## Gate C — matched baselines

**NOT RUN / NOT AUTHORIZED.** The handoff requires a family-cleared binder-specific cohort with a physically eligible contact-retaining G- before pose-specific ProteinMPNN/LigandMPNN/other sequence-model scoring. Current data provide neither multiple clean binder families nor one T050 G- passing the frozen physical gate. Running native NLL, G+ versus G0, or selecting one of the ten full-C-alpha-retention failures would answer a different question after seeing the data.

Therefore this branch generated **no official ProteinMPNN, complex ProteinMPNN, LigandMPNN, RedNet, AntiFold, ESM, PST or successor score for external source/pose selection**. No original validation/final holdout record was model-scored.

## Decision and exact surviving gap

The current data do **not** validate or falsify a new architecture. They invalidate the *current external test construction*: there is no independently screened binder-specific, same-native-backbone, contact-retaining physically plausible competing-pose cohort under the frozen rules.

The narrow empirical question still not answered by this branch is: **on truly unseen target and binder families, can a sequence designer change 20-AA preferences at the same binder design positions in response to a physically plausible, contact-retaining alternate pose of the same target, beyond strong same-information complex inverse-folding baselines?** Current frozen sources cannot test that question defensibly.

Under the handoff STOP rule, Gate C and new-model training stop here. Any later attempt must be a **new, prospectively versioned source/decoy protocol** frozen before inspecting candidate geometry or model scores; it must not backfill the failed T050 predictor gate, relax family/domain thresholds, or reuse the original validation/final holdout for selection.

## Primary machine-readable evidence

- `results/external_binder_source_freeze_20261006/source_manifest.json`
- `results/external_capri_binder_queue_20261006/manifest.json`
- `results/external_binder_family_screen_20261006/manifest.json`
- `results/external_capri_t050_pose_screen_20261006/audit.json`
- `docs/EXTERNAL_BINDER_DATA_PROGRESS_20261006.md`

No Actions workflow was launched because no eligible cohort reached a long-running baseline stage.
