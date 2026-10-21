# V50 — 20-substitution background-shift benchmark
22 October 2026. An investigation, not validated novelty or a de novo binder result.

## Research decision
The repository already has a true V49-conditioned internal GATv2-to-ESM-2 software prototype in research/internal-v49-esm2-gatv2-prototype-20261022. This worktree branches from it rather than overwriting any branch. Our next obstacle is the biology/experimental-data task: measured effects on independently held-out highly modified backgrounds, not coding the same connection again.

The proposed narrower contribution is to learn when experiment-backed partner-specific mutation responses remain usable across altered protein backgrounds, allowing the evidence to condition structural GATv2 messages INSIDE a pretrained ESM-2 rather than output reranking. This is a hypothesis, not established novelty.

Major close prior art:
- Fitness Translocation (Bioinformatics, June 2026): homolog-based measured fitness transfer with PLM embeddings and conservative source selection.
- GMMA (J. Mol. Biol. 2023): additive mutation-effect inference from multiply substituted GFP.
- JUN/bZIP (Nature Communications 2024): ~26,648 measured mutant-partner interactions; a mechanistic model captures global and partner-specific changes.
- LM-Design, SPURS, and related adapters; structural fusion and gating have prior art.
Thus novelty is NOT proven by adding V49, ESM-2, GATv2 or docking to a schematic.

## Definition: 20 substitutions
For equal-length sequences Hamming distance between reference A and proposed X must be exactly 20. This is a benchmark axis and NOT de novo fold novelty. For a 100-residue reference that is 20%, but for a 62-residue JUN experimental construct it is about 32%. With indels, require a documented residue alignment, no implicit Hamming comparison.

A single-mutant response measured on A does not imply the response of the same change applied after 20 other substitutions on X: background dependence and epistasis are out-of-distribution. A valid benchmark needs measured multimutant outcome labels, not a table of 20 additive guesses.

## Frozen V49 and information contract
V49 requires matched mutation identities in the SAME mutable reference background across related measured partner contexts, plus a measured sparse calibration panel for new partner E. X (20 changes from A) is not the same mutable reference. Docking scores cannot silently replace experimentally measured responses with equivalent physical interpretation. New E with zero measured calibration is beyond frozen V49 validation.

For internal conditioning, enforce explicit (background, partner, mutation, measured-or-computed, assay, reference, structure provenance) keys and availability masks. Never expose target evaluation labels or masked native residue identity through V49 features. A no-E-calibration neural student is a distinct unvalidated method, not unchanged V49.

## Pre-registered comparison for a future compatible joined measured dataset
On exactly matched held-out items and equal experimental-information budgets:
A. ESM-2 sequence-only;
B. original target-interface GATv2 within ESM-2;
C. frozen V49 only where access requirements hold;
D. ESM-2 with response memory but no GATv2;
E. structural/scoring only;
F. true response-conditioned 3D GATv2 inside ESM-2;
G. equal-budget simple late fusion;
plus shuffled memory, shuffled geometry, missing E calibration, gate-off and identical-capacity controls.

A direct measured-response endpoint is necessary. Native residue recovery is not evidence of better binding. Primary metric: family-held-out Spearman; secondary: top-k precision, calibration error and worst-family performance. Use 3 distinct seeds, predeclared validation protocol, family-level confidence intervals, and independent confirmation. Split by both mutable background and partner group. Seal the original final holdout.

No real 3D structure, measured assay and mutation ID should be joined across unrelated constructs without explicit matching. Do not invent geometry when JUN partner profiles lack corresponding variant-complex structures.

## Executed phase 0: published GFP fluorescence multi-mutant audit
Published source: Somermeyer et al., eLife 2022, https://github.com/aequorea238/Orthologous_GFP_Fitness_Peaks
File: data/final_datasets/amacGFP_cgreGFP_ppluGFP2__final_aminoacid_genotypes_to_brightness.csv
Downloaded raw bytes to local D drive only; raw GFP data is not committed. File SHA256 41eb96cbaba255e64f4d229b20f6e53bf2e512ba0953bc032697e7b82c6f3ca8.

The audit parses each native-background mutation list and rejects stop/invalid or nonpositive measurements. It learns an additive log10 fluorescence baseline from WT and SINGLE mutants of the same gene, then evaluates only measured >=3-substitution mutants with ALL their single effects observed. This is a transparent baseline and is NOT V49 or any neural training.

89,429 valid; 4,496 excluded (listed exclusions include stop codons). Apparent >=20-mutation records: amacGFP 11; cgreGFP 1; ppluGFP 0. None of the >=20 genotypes has all its single-mutant effect components observed. Thus there is no defensible 20-substitution prediction validation.

Within-gene additive Spearman on fully supported >=3-substitution records: amacGFP ~0.886, cgreGFP ~0.823, ppluGFP ~0.911. These are NOT cross-homolog transfer results, and evaluation at 20 is absent. Baseline metrics by mutation count and count-only control are archived in JSON.

GFP fluorescence is NOT protein-protein binding and these 3 GFP homologs do not constitute matched V49 partner landscapes. This phase only audits multi-mutant coverage and the extent of background extrapolation. The dataset cannot validate original binder design or a joint 3D V49/GATv2 system.

## Explicit go/no-go gates
- A public assay has measured outcomes at approximately 20 substitutions and enough independent holdout observations to evaluate => MAY PROCEED; otherwise STOP with a coverage report.
- Same mutant background, partner and structural inputs are matched and verified => MAY TEST STRUCTURE; otherwise STOP with a data-contract error.
- All model comparisons use equal measured-label budgets and independent disjoint families => MAY CLAIM RELATIVE GAIN; otherwise exploratory only.
- A candidate improves a computational docking score but no measured phenotype endpoint => claim only proxy optimization, never experimentally improved binding.
- Any generalization claim requires prospective independent replication, not repeated selection on JUN.

## Next tasks
1. Audit availability and quality of truly measured highly modified sequences, preferably in benign homolog families.
2. Find a PUBLIC dataset that also supports multiple partner-conditioned experimental responses and matched structures for the *same* mutant backgrounds; do not assume different studies align.
3. Compare direct structural scores and measured-response transfer with a predeclared diagnostic, then test the existing internal conditioning module only if information content is demonstrated.
4. Evaluate equal-budget baselines and a 20-substitution independent holdout, preserving all negative results.

No GPU hours should be spent optimizing an architecture before a valid measured task-matched dataset is found. Original frozen V49 publication repository, PR 5/6, Gate C failures, all concurrent branches and protected holdout remain untouched.
