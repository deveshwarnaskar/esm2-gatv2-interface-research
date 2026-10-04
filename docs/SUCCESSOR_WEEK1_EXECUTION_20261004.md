# Successor week-1 execution checkpoint — 2026-10-04

Goal: by the end of the week, either freeze the mechanism with a defensible collision memo and first positive mechanistic evidence, or reject it before expensive scaling.

## Immediate order

1. Finish the exact full-text collision audit for ProteinMPNN, LM-Design, RLA, Refold, LOGICA, RedNet, EvoStruct, SurfDesign and any 2026 target-conditioned inverse-folding work.
2. Freeze a physically credible paired-pose pilot cohort. Prefer established docking alternatives/benchmarks over endless hand-written rigid transforms.
3. Run strong existing inverse-folding models under three matched conditions: binder only, native target pose, plausible wrong target pose.
4. Measure per-residue marginal target-interface contribution on identical design positions.
5. Freeze or reject the successor mechanism from the evidence.
6. Only then scale training.

## Week-1 kill test

For the same target, binder backbone, binder sequence context and design mask:

- A: binder only;
- B: binder + target in native/near-native pose `G+`;
- C: binder + the same target in plausible wrong pose `G-`.

For each design residue `i`:

`Delta_i+ = log p_i(y_i | B,T,G+) - log p_i(y_i | B)`

`Delta_i- = log p_i(y_i | B,T,G-) - log p_i(y_i | B)`

Primary question: does `Delta_i+ - Delta_i-` remain positive and nontrivial across prospectively separated families?

If ProteinMPNN or another strong established system already reproduces this behavior robustly under the same intervention, architecture novelty becomes much weaker and must be reformulated before scaling.

## Required artifacts

- `01_prior_art/capability_matrix.csv`
- `01_prior_art/collision_memo.md`
- `01_prior_art/source_ledger.json`
- `02_data/paired_pose_manifest.json`
- `02_data/exclusions.json`
- `02_data/family_clusters.json`
- `03_baselines/proteinmpnn_binder_only.jsonl`
- `03_baselines/proteinmpnn_native_pose.jsonl`
- `03_baselines/proteinmpnn_wrong_pose.jsonl`
- `04_architecture/ARCHITECTURE_SPEC_V1.md`
- `04_architecture/CLAIM_BOUNDARY.md`
- `04_architecture/ABLATIONS.md`
- `05_pilot/residue_level_results.jsonl`
- `06_analysis/intervention_analysis.csv`
- `06_analysis/GO_NO_GO.md`

Every model result must record git SHA, checkpoint SHA, data-manifest SHA, pose SHA, seed and config SHA.

## Continue criterion

Continue beyond a pilot only if all are true:

- the exact mechanism survives the final collision audit;
- established inverse-folding baselines do not already solve the controlled endpoint;
- native and wrong poses are physically credible and matched rather than trivial;
- the paired contribution effect is directionally consistent on separated families;
- the effect is not explained by decoy-generator shortcuts;
- target-identity ablation shows the model uses target chemistry, not just anonymous geometry.

Otherwise preserve the result and pivot at the capability level rather than adding cosmetic architecture complexity.
