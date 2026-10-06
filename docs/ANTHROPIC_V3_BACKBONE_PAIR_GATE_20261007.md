# Anthropic V3 bounded fixed-backbone coordinate gate — frozen 2026-10-07

This protocol was written **after score-blind aggregate metadata** and **before selecting any design pair or inspecting case-level binding outcomes**. It does not amend the original source/split freeze. Source docs/tables archive SHA-256 `bb7d45f9957bee70e715191566577d59e69363e42f18981aa96468b4b6547dec`; exact source ref `9e1b816` as shown in the release commit history (full SHA resolution pending). All downloaded design models must match `manifests/structures_manifest.csv` SHA-256.

## Deterministic bounded selection

- Consider 15 assay-interpretable target labels; exclude mature GDF-8, whose wet-lab result is inconclusive. Latent GDF-8 can remain for single-vendor Adaptyv feasibility but will not be called a two-vendor confirmation.
- In each target, eligible *metadata* rows have different ordered sequences, same non-null first-step `ancestor_design_id`, and `design_model_status` in `ordered_sequence_all_atom`, `ordered_sequence_backbone`, `ordered_sequence_threaded_on_design_backbone`. Require manifest `designed.cif` on both.
- Sort by target name, ancestor ID (string), then `uuid` (string). Select the first group with at least two different sequences and take the first two UUIDs with different sequences. **Exactly one pair per target**, even if it fails geometry. Preserve the selected and rejected pairs. No binding, Kd, co-fold score, source design rank, or model output participates in selection.
- At most 30 CIF downloads; abort if manifest summed bytes exceed 50 MiB, or any file fails SHA/structure parsing. Never silently skip a failed selected pair to find a better one.

## Geometric pass criteria (predeclared)

- Source `designed.cif`: binder is chain A; target is all other protein chains. Use only N/CA/C/O and residue keys (chain ID, residue number, insertion code); missing binder atom at either member fails, mismatched binder backbone residue keys fails. Co-fold structures cannot substitute for missing design models.
- Kabsch-align binder backbones locally and require binder N/CA/C/O RMSD ≤0.5 Å over the complete shared backbone. This tests scaffold equivalence, not sequence fitness.
- Kabsch-align target protein backbones, require ≥50 matched target atoms and target RMSD ≤2.0 Å. After that target alignment, require binder Cα pose RMSD ≤2.0 Å over the shared positions. This tests nearly the same target-relative pose; different poses are recorded, not called fixed-geometry sequence variants.
- Count design-position sequence differences from published ordered sequences but do not cherry-pick by their identities. No design mask is assumed yet. Cases with identical sequence fail selection; all measured effects remain unopened.
- These coordinate gates are heuristics for a bounded **source feasibility** screen. Passing one or more pairs does not establish an independent-family cohort, a same-assay measured variant effect, structural accuracy of predictions, a valid target-allele matrix, or novelty. Failing all first-per-target pairs does not prove no group exists among the 444; expand only under a new versioned score-blind protocol.

## Outputs and guards

Machine-readable record for every selected target/pair: UUIDs, root lineage ID, manifest paths/checksums, sequence difference count, atoms matched, local binder RMSD, target RMSD, target-aligned binder pose RMSD, explicit rejection reasons. Summary count of attempted/pass/reject by reason. Do not read `binder_final`, `adaptyv_binding`, `twist_binding`, Kd, `ipsae`, `sc_dockq` or protected project holdout metrics. Record Actions run/artifact SHA and commit negative results. No model training or baseline selection based on this small audit.
