# V51 GFP homolog-transfer experiment — 22 October 2026

## Status: real experimental data tested; internal bridge tests passed; biological advantage NOT established

This is a dedicated branch from V50 / the original internal V49-conditioned ESM-2 + interface GATv2 software prototype. It does not overwrite V49, PR #5, PR #6, earlier negative results, or the protected holdout.

### Hypothesis and prior art
Can measured mutation effects from one naturally distant homolog carry information useful for predicting mutation effects in another protein background? This is a preliminary prerequisite for the proposed ~20-substitution changed-background system.

**This question is not novel alone:** Fitness Translocation, Bioinformatics (June 2026), uses protein language-model embeddings to transfer homolog fitness effects; GMMA 2023 and Somermeyer et al. eLife 2022 provide related precedent. We are not claiming a novel mechanism based on the present results.

### Actual inputs
Published benign GFP fluorescence measurements from:
https://github.com/aequorea238/Orthologous_GFP_Fitness_Peaks

- amacGFP (the original 3-family export): SHA256 41eb96cbaba255e64f4d229b20f6e53bf2e512ba0953bc032697e7b82c6f3ca8
- avGFP (the original avGFP export): SHA256 d1dff2f960eea251d3d21e4c04a7704622ae3ac7f77f8e7e04eaa09c597ef1e8
- Reference wildtype avGFP and amacGFP have ~82% amino-acid identity per original article, i.e. substantial natural background divergence. This is *not* a measured 20-additional-mutations variant of the same protein.

Reference-alignment contract: match only if pseudo-aligned residue index AND wildtype amino acid AND substituted amino acid are identical, and the genotype is a single substitution under both pseudo and native numbering. Reject stop codons, multiple substitutions, pseudo/native inconsistencies, and nonfinite data. Effects are log10 fluorescence differences relative to **the wildtype of the corresponding measured family**. Exact raw source hashes pinned in JSON.

### Real experiment
744 mutation identities matched across the two measured reference backgrounds.
- Direct source-to-target mutation-response Spearman = **0.49702336** in either direction (Spearman is symmetric), compared with a different random-permutation negative control near zero.
- 1500-bootstrap exploratory interval resampling author-aligned residue POSITIONS, not independent mutations: **[0.417873, 0.574031]**. This is a confidence interval within only TWO studied families, **not** evidence that the model generalizes to previously unseen families.
- Thirty fixed-seed repeated target calibration partitions with 12 observed target single-mutant labels; all other matched target single-mutant outcomes held out from fitting.
- Mean Spearman of naive 12-anchor affine ridge: **0.396656**; an exploratory 12-label reliability guard: **0.427736**. Both average below the 0.497 source-only rank correlation. Only 17/30 and 19/30 target-specific fits reduced uncalibrated MAE depending on direction.
- Three of thirty naive ridge fits had a negative coefficient, reversing the rank of all source mutation effects. A source-only correlation alone does not guarantee a tiny target calibration correctly recovers the transfer direction.
- NOTE: 30 repeats are NOT 30 independent proteins or biological replications. Repeats share the same measured source/target protein pair.

This supports **useful cross-homolog statistical signal**, but cautions against unqualified injection of a small measured response panel. It does not validate V49 across 20-substitution backgrounds. Frozen V49 requires more than one source partner response landscape on a fixed mutable reference plus target calibration; these GFP fluorescence data do NOT provide that original setting.

### Internal architecture software verification
In WSL Ubuntu-24.04 with the existing PyTorch + fair-esm environment, running tests/test_v49_internal_adapter.py succeeded: **7/7 tests**. This includes a real official pretrained ESM-2 8M forward, frozen V49 operator, graph-attention change to internal hidden states, gradient flow, and masked-label leakage guard. The original graph in these tests is synthetic, not an independently validated X–E interface.

### Interpretation for a non-Lego internal mechanism
Do not insert raw V49/docking responses into every residue unconditionally. A future trainable adapter would need *explicit* evidence provenance, aligned residue mapping, background divergence, sparse-evidence uncertainty, pose validity and a learned abstention/no-harm path. Test whether conditioning **changes attention** and whether it improves independently measured outcomes beyond equivalent-access late fusion. The present measured data are fluorescence-only and lack binder–target pose or multi-partner V49 geometry, so no GATv2 biological benefit can be measured on them.

### Reproduce

From Ubuntu-24.04 and repo root (no ML framework needed for transfer benchmark):

    python3 benchmarks/v51_gfp_cross_homolog_20261022/test_transfer.py

    python3 benchmarks/v51_gfp_cross_homolog_20261022/run_transfer.py \
      --av path/to/avgfp_aminoacid_brightness.csv \
      --amac path/to/orthologous_gfp_aminoacid_brightness.csv \
      --out benchmarks/v51_gfp_cross_homolog_20261022/homolog_transfer_result.json

The raw third-party CSVs remain on local D: outside this worktree and are not committed.

For internal actual ESM-2 hook software verification, use the environment with fair-esm and torch:

    PYTHONPATH=src python tests/test_v49_internal_adapter.py

### Next scientific gate
Obtain task-matched independent non-sensitive protein-interaction data with explicit wildtype/mutant background identities, partner sequence, measured effects, real matched 3D complex geometry, and heldout ~20-changed sequence backgrounds. A complete matrix of B/C/D measurements for one wildtype and predicted docking E scores is NOT itself measured experimental evidence about the changed X background.

Predeclare family-heldout endpoints and use actual consistent model comparisons:
1) direct docking/structural score;
2) sequence-only;
3) experimental-transfer-only;
4) real internal response-conditioned interface GATv2;
5) equal-input late fusion;
6) response/geometry shuffles and missing-response fallback.

Only proceed to architecture training if the inputs and task labels are valid. Do not repeatedly optimize on the prior JUN holdout or GFP observations. De novo physical function still needs independent experimental evidence; digital benchmarking can test recovery of public measurements that are hidden from training.
