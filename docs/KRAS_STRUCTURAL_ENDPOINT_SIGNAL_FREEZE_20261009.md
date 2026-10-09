# KRAS structural endpoint signal gate — freeze — 2026-10-09

**Status: FROZEN BEFORE AGGREGATE ASSAY/STRUCTURE SIGNAL IS COMPUTED. Novelty claim: NONE. This is an evidence-source gate, not a new architecture.**

V19-SR and SR2 failed on the sequence-only V8 development partition. Per the frozen SR2 stopping rule, the project will not tune another sequence-only head on that partition. The next step changes the evidence source: a repeated-partner KRAS DMS panel with five already-passed experimental/fixed-backbone partner structures.

## Frozen sources

Use Weng et al. Nature 2024 Supplementary Table 4, SHA256 `10dd1e5f2c32f1d7dd02c0da514dc12c32084659fe7d7e3f1df702c7eec5a4a3`, plus the six PDB files and exact hashes pinned in `results/v7_paired_target_source_freeze_20261008/kras_source_pin.json`.

Use only the five partner contexts that passed the previously frozen score-blind structure harmonization gate:

- RAF1 (`BindingPCA RAF1RBD`, 6VJJ);
- PIK3CG (`BindingPCA PIK3CGRBD`, 1HE8);
- RALGDS (`BindingPCA RALGDSRBD`, 1LFD);
- DARPin K27 (`BindingPCA DARPin K27`, 5O2S);
- DARPin K55 (`BindingPCA DARPin K55`, 5O2T).

SOS1 remains excluded because its frozen harmonized structure failed the severe-clash gate. No structure threshold is reopened.

## Score-blind mutation cohort

Use canonical single-amino-acid substitutions only (`Nham_aa = 1`), exclude stop substitutions, and require the exact substitution to be observed in all five assays. Map the 187-aa assay WT sequence to canonical 6VJJ:A by deterministic global sequence alignment; keep only substitutions whose WT identity matches a canonical residue with complete N/CA/C/O atoms.

No assay value may decide which mutation, position, or partner is retained.

## Assay effect definition

For each assay/block, subtract that block's WT `fitness` value from the variant `fitness`. If the same exact substitution appears in multiple blocks for one assay, take the unweighted arithmetic mean of the block-centered effects.

To remove assay-scale differences before cross-partner comparison, divide each assay's centered effects by `1.4826 * MAD` computed over the frozen common-mutation cohort. Do not recenter after WT subtraction.

## Structural exposure definition

Reproduce the already-frozen KRAS harmonization transform exactly. For each mapped KRAS position and each passing partner context, define `contact(T)=1` if any canonical-residue heavy atom lies within 5.0 A of any transformed partner heavy atom; otherwise 0. This is the same heavy-atom contact cutoff used in the V7 structure gate.

For each mapped position and partner, compute `M(position,T)` as the mean absolute scaled mutation effect across all frozen substitutions at that position.

## Primary endpoint

At a position, consider every unordered partner pair for which exactly one partner contacts the mutated position. For each such pair compute:

`S = M(position, contacting_partner) - M(position, noncontacting_partner)`.

Average `S` across eligible partner pairs within the position, then average equally across positions. Thus positions, not mutation rows, are the statistical units.

Require at least 10 positions with at least one contact/non-contact partner switch.

Uncertainty: 20,000 deterministic bootstrap resamples of eligible positions, seed `20261009`.

Null: 5,000 deterministic permutations, seed `20261010`, independently permuting each partner's contact vector across eligible positions while preserving its contact prevalence. Recompute the same position-macro statistic for every permutation.

The structural endpoint signal gate passes only if all are true:

1. observed position-macro mean `S > 0`;
2. bootstrap 95% lower bound `> 0`;
3. one-sided permutation `p < 0.05`;
4. at least 10 eligible positions contribute.

A pass means local partner geometry contains measurable information about where mutations have partner-specific functional impact in this one KRAS family. It does not establish a novel architecture, binding free energy accuracy, cross-family generalization, or de novo design success.

A failure stops immediate structure-conditioned architecture fitting on this KRAS route; thresholds/features are not changed post hoc and called the same gate.
