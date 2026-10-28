# V74 validation-only complete component comparison

### Dataset and integrity

All scores on the SAME 128 SAbDab2 development-VALIDATION complexes previously used in V65–V72. Original FIT/train not read by V74 and original publisher TEST never opened/scored, weights never updated.
Frozen V74 run time 72.6s. CMLM reproduced historical V65 results exactly (interface/full macro).

### Measured interface and full native amino acid recovery

| Method | Interface | Full sequence | Interpretation |
|---|---:|---:|---|
| ESM-2 only, all masked | 3.355% | 6.178% | V74 new frozen inference-only |
| ESM-2 conditional on CMLM guesses | 12.661% | 22.135% | V74 new frozen inference-only |
| ProteinMPNN-CMLM only | 47.714% | 53.675% | V74 new frozen inference-only |
| Frozen CMLM + frozen ESM-2 direct 50/50 log-score blend | 46.942% | 53.769% | V74 new frozen inference-only |
| V65 CMLM + frozen ESM2 + trained correction (no graph), 4-seed mean | 59.515% | 80.802% | trained correction |
| V65 CMLM + ESM2 + correction + mean, 4-seed mean | 57.460% | 79.766% | trained graph |
| V65 CMLM + ESM2 + correction + gatv2, 4-seed mean | 57.080% | 79.654% | trained graph |
| V66 repaired graph mean, 4-seed mean | 57.034% | 79.560% | trained graph |
| V66 repaired graph gatv2, 4-seed mean | 57.270% | 79.563% | trained graph |
| V68 rotation-invariant local-frame GATv2, 4-seed mean | 57.039% | 79.577% | trained graph |
| V69 trained signed gate aligned, 4-seed mean | 59.498% | 80.751% | trained gated graph |
| V69 trained signed gate shuffled, 4-seed mean | 59.570% | 80.808% | trained gated graph |
| V72 no_graph_2_seed | 59.447% | 80.956% | final fixed ensemble |
| V72 no_graph_4_seed | 59.518% | 81.018% | final fixed ensemble |
| V72 disagreement_gated_25pct_graph | 59.862% | 81.159% | final fixed ensemble |
| V72 no_graph_seed11 | 59.575% | 80.799% | final fixed ensemble |
| V72 no_graph_seed23 | 59.155% | 80.802% | final fixed ensemble |

### Fixed frozen baseline findings
- Direct frozen CMLM/ESM2 50/50 blend vs CMLM alone: **-0.772 percentage points interface** and **+0.094 pp full**.
- Family-cluster descriptive bootstrap (2000 resamples, previously visited VAL) for the frozen fusion minus CMLM interface: [-1.900,+0.275] pp.
- FIT-trained no-graph structural correction with frozen pretrained CMLM+ESM2 vs original CMLM: **+11.801 pp** interface (NOT an ESM2-only causal gain).
- V72 selective gated graph vs matched two-seed no-graph ensemble: **+0.415 pp** interface.

### Important distinctions

- ESM2 alone here only sees an all-mask sequence of the correct binder LENGTH. It is unconditioned on antibody backbone or antigen; its weak score is not a fair structure-conditioned inverse-folding comparison.
- CMLM-guided masked ESM2 sees only CMLM-predicted context and has each scored position individually masked in a fixed five-way partition; no true binder AA tokens enter either prediction.
- The frozen 50/50 blend is NOT the same as the **trained** V65 no-graph structural-injection + correction model. A learned adapter can use ESM2 features in a qualitatively different way.
- We did NOT evaluate a matched trained CMLM+correction with ESM2 disabled or an ESM2+correction without CMLM. Doing so fairly would require newly trained controls on FIT only.
- Interface means 10Å CA contact subset; reported macro is mean of per-protein residue-accuracy. Multi-seed means and actual ensembles are different estimators; do not compare them as if identical fits.
- The development VAL set has been revisited repeatedly; these are exploratory diagnostics rather than independent post-selection confirmation.
- There is no measured binding affinity, RFdiffusion de novo generated-structure success or independent final publisher TEST accuracy.

### Reproducibility

Protocol docs/V74_VALIDATION_ONLY_COMPONENT_PROTOCOL_20261028.md, exact source scripts/v74_component_evaluator_20261028.py; machine-readable results, per-complex metrics and hashes under results/v74_20261028; historical model sources retained unchanged.
