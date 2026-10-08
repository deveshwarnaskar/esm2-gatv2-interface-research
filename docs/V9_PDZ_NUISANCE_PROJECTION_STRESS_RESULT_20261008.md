# V9 PDZ nuisance-projection stress-test result — 2026-10-08

**Status: `MATERIAL_SIGNAL_ERASURE_RISK`. Novelty claim: NONE. Hard nuisance-projection successor: NOT promoted. Original final holdout: UNTOUCHED.**

This executes `docs/V9_PDZ_NUISANCE_PROJECTION_STRESS_FREEZE_20261008.md` without changing the predeclared thresholds after looking at position-level outcomes. It is a direct measured-data geometry diagnostic, not architecture training.

## Frozen source and reproducibility

The test reused the exact original-background PDZ source bytes already pinned by the independent audit (Lehner-lab source commit `657054dda770465c108869e2b68e7035713c14b4`, Zenodo record `15978782`). Only exact protein-level single substitutions with direct `fitness_norm` measurements in both target contexts and direct original-background abundance were used.

The complete calculation was executed twice from the same pinned inputs. `projection_stress.json` was byte-identical across both runs.

Result SHA256:

`6b9f9cdff3083c958a7b4dba982cbf7edf9b192d8be4d43a401d4ddffb508239`

## Position-level coverage

The predeclared requirement was at least 15 distinct measured mutant amino-acid alternatives per WT residue position.

- eligible positions before degeneracy: **60**;
- degenerate positions: **0**;
- nondegenerate positions: **60**;
- positions with squared cosine overlap `c2 >= 0.25`: **29 / 60 = 48.33%**.

The underpowered threshold was fewer than 20 positions, so this diagnostic clears its minimum descriptive coverage requirement.

## Primary geometry result

For each position, the measured target-contrast vector across amino-acid alternatives was projected away from the measured abundance direction under the frozen uniform observed-category Euclidean geometry.

Across 60 positions with equal position weight:

- mean target-contrast energy retained after projection: **0.6592**;
- 10,000-position-bootstrap 95% interval for the mean retained fraction: **[0.5738, 0.7421]**;
- median retained fraction: **0.8277**;
- lower quartile retained fraction: **0.3492**;
- mean squared quality/contrast overlap: **0.3408**;
- median squared overlap: **0.1723**;
- maximum squared overlap: **0.9152**.

The freeze declared a material signal-erasure warning if at least 25% of eligible positions had `c2 >= 0.25`. The observed fraction is **48.33%**, so that flag fires.

## Amino-acid decision stability

Projection did not merely rescale every position:

- mean Spearman rank correlation between original target-contrast and projected target-contrast amino-acid vectors: **0.7901**;
- bootstrap 95% interval for the equal-position mean rank correlation: **[0.7340, 0.8428]**;
- top-ranked amino-acid alternative was preserved at only **61.67%** of positions;
- mean top-3 set Jaccard similarity: **0.595**.

The freeze declared top-1 preservation below 0.70 to be non-benign. The observed **0.6167** triggers that flag.

The pooled median retained-energy fraction, **0.8277**, is just above the separately frozen 0.80 median threshold, so that particular flag does not fire. The final predeclared status is nevertheless `MATERIAL_SIGNAL_ERASURE_RISK` because two independent frozen risk criteria do fire.

## Important stratum difference

The signal overlap is not uniform across the two homologous PDZ systems. The largest stratum, NHERF3-PDZ1 block 2 (48 eligible positions), retained a median **0.7261** of target-contrast energy after projection and preserved the top-ranked alternative at **62.5%** of positions. PSD95-PDZ2 block 1 (10 positions) was much less affected, with median retained fraction **0.9525** and top-1 preservation **70%**.

This heterogeneity reinforces the earlier measured-control result: quality/interaction separability is source/context dependent and cannot be asserted purely from an algebraic constraint.

## Scientific decision

The hard nuisance-orthogonal successor is **not promoted as the leading architecture**.

This result does not prove that every possible Fisher-metric projection is useless. The present geometry is uniform over directly observed amino-acid alternatives, not the exact ProteinMPNN-induced Fisher metric. It does show something more basic: in real measured amino-acid landscapes, target-difference signal and a measured abundance direction frequently occupy the same categorical direction. A hard operator that removes a nominated quality direction can therefore remove experimentally observed target-specific ranking information.

Accordingly, the project must not claim that quality non-leakage is biologically harmless “by construction.” Any later constrained model would need an endpoint that demonstrates both nuisance control and retention of genuine context signal.

## What remains unproven

- no novel architecture has been established;
- no unseen-family benefit has been established;
- no calibrated 20-AA target-conditioned design distribution has been established;
- no fixed-backbone structural target-switch mechanism has passed a structure gate;
- the original final holdout remains sealed;
- V8 confirmation remains unevaluated after its development failure.

## Immediate next action

Do not rescue the hard projection by changing its metric post hoc. The next mechanism search should prefer formulations that **condition on, marginalize over, or explicitly model quality uncertainty** rather than deleting every target-specific component aligned with a quality direction. Before another fit, the candidate must also survive the latest exact prior-art frontier, including Chamaileon cross-context co-design, ProteinGuide property-guided ProteinMPNN, BA-DDG, MoCHI, MIPPI/PLM-interact, PPIFormer/DSSA-PPI, ReCLIP, Odin-Multi and the already preserved collision ledger.
