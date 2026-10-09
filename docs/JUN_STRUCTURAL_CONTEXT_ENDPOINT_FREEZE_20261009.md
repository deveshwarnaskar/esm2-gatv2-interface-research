# JUN structural-context endpoint gate — freeze — 2026-10-09

**Status: FROZEN BEFORE THE STRUCTURE/ASSAY ASSOCIATION IS COMPUTED. Novelty claim: NONE. No architecture fitting is authorized by this file.**

The sequence-only V19-SR/SR2 gates failed, and the separately frozen KRAS contact-localization endpoint did not pass its prospective uncertainty criteria. This gate changes the evidence source and the structural question rather than tuning either failed endpoint.

## Frozen source

Use Bendel et al., Nature Communications 15, 8868 (2024), DOI `10.1038/s41467-024-53195-4`.

- Supplementary Data 3 SHA256: `05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236`.
- Physical partner table SHA256: `681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da` at source-code revision `7f8eb6e6a55da5c96be49082e0ac23179db809e3`.
- Use exactly the five partner contexts prospectively selected by the source paper for deposited AlphaFold2-multimer complexes: FOS, JUN, BATF2, MAF and DDIT3.

Pinned ModelArchive accessions and downloaded coordinate SHA256 values:

- FOS `ma-umsl9`: `cdddc6cfbd1aa37f1cab6679e8a4dccfc40a3a2957a4937ca790bcf940de7d4f`;
- JUN `ma-pvzu3`: `02ba0fb6239c8bbe02d8056798ae67812a0ef0dc434e595417e12aa253a3cda4`;
- BATF2 `ma-dv38s`: `af7cb8c4e73df0cb42f8309bb87ad6d5916c7e6efa2fb95dae5dfd634a87b328`;
- MAF `ma-stsaw`: `77e8ebba7cea7faafa4881c1d5d65b5a5f02517caaf06c524bf4ce8cb8ddf37c`;
- DDIT3 `ma-fruyw`: `14eecdabd3f073240df6dab690b0d728e1b1c8b553a85ebe5670890c5d11e2b7`.

These are predicted structures. A pass is exploratory structural evidence, not experimental structure validation.

## Frozen structure QC

For every model require chain A to exactly match the 62-aa JUN sequence and chain B to exactly match the corresponding pinned partner sequence. Use the FOS-model JUN chain as the canonical JUN backbone. Align each other JUN chain to it using all available matched C-alpha atoms and Kabsch rigid alignment, then apply the same transform to its partner chain.

All five models must pass before the assay endpoint is read:

1. at least 60 matched JUN C-alpha positions;
2. JUN backbone C-alpha RMSD after alignment `<= 2.0 A`;
3. minimum transformed interchain heavy-atom distance `>= 1.5 A`;
4. at least 10 JUN positions with a partner C-alpha within `8.0 A`.

If any model fails, stop this gate without changing thresholds or dropping that partner.

## Frozen measured specificity profiles

Use source rows with `filt = FALSE`, `STOP = FALSE`, exactly one JUN amino-acid substitution relative to WT, and finite source-provided `spe`. Do not reinterpret absolute assay scales. `spe` is used because the source thermodynamic model explicitly separates partner-common mutation effects from partner-specific residual effects.

For JUN position `i`, partner `T`, and mutant amino acid `a`, let `m_i(a,T)` be the published `spe` value. For a pair of partners, require at least 15 shared canonical mutant amino acids at the position.

## Frozen local structural environment

For JUN C-alpha position `i` and each partner residue `j`, calculate transformed C-alpha distance `d_ij`. Define a positional amino-acid contact feature with repository-standard 8-A interface support:

`F_i(T)[j,a] = max(0, 1 - d_ij/8) * 1[partner_j = a]`.

The 62 x 20 matrix is flattened. For partner pair `(T1,T2)`, structural-context distance is cosine distance between `F_i(T1)` and `F_i(T2)`. No assay outcome enters this feature.

Measured preference-profile distance for the same pair is:

`Y_i(T1,T2) = RMS_a( m_i(a,T1) - m_i(a,T2) )`

over the shared finite mutant amino acids.

## Primary statistic and gate

Within each JUN position, compute Spearman correlation across the 10 partner pairs between structural-context distance and measured preference-profile distance. A position is eligible only if at least 6 partner pairs satisfy the >=15-mutant rule and both the structural distances and measured profile distances are nonconstant.

Primary statistic: equal-position mean Spearman correlation.

Uncertainty: 20,000 deterministic bootstrap resamples of eligible positions, seed `20261009`.

Null: 5,000 deterministic permutations, seed `20261011`. Within each position independently permute the five partner labels attached to the structural environments, recompute all pairwise structural distances and the equal-position mean Spearman statistic, while leaving measured profiles fixed. **Implementation clarification added after an initial execution aborted without writing any result:** if a particular within-position label permutation makes the structural distances constant on that position's measured-pair subset so Spearman is undefined, redraw that position's partner permutation from the same seeded RNG until the statistic is defined (maximum 1,000 redraws, otherwise abort). This conditions the null on the statistic's predeclared domain and does not alter the observed cohort or statistic.

The gate passes only if all are true:

1. at least 20 eligible JUN positions;
2. observed equal-position mean Spearman `> 0`;
3. bootstrap 95% lower bound `> 0`;
4. one-sided permutation `p < 0.05`.

A pass means the deposited partner-specific structural environments contain measurable information about the partner-specific amino-acid preference shifts in this one bZIP family. It does not establish a novel architecture, family generalization, de novo binder success, or real-world failure-rate reduction.

A fail stops immediate structure-conditioned architecture fitting on this JUN endpoint. Do not tune the 8-A support, environment representation, target subset, `spe` endpoint, or statistical threshold after observing the result and call it the same gate.
