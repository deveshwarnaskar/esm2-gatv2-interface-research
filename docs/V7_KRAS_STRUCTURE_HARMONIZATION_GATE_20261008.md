# V7 KRAS fixed-backbone structure harmonization gate — 2026-10-08

**Status: SCORE-BLIND STRUCTURE GATE. Assay outcomes/model predictions must not be used to alter this gate. Novelty claim: NONE.**

The KRAS repeated-partner source is useful only if its six partner structures can be represented without allowing the binder backbone itself to change with target identity. This gate therefore freezes a single canonical KRAS backbone and a deterministic homolog/complex transfer procedure **before** any sequence-model evaluation.

## Source and pinned complex choices

Weng et al. (*Nature* 2024, DOI `10.1038/s41586-023-06954-0`) use the following experimentally determined Ras-partner complexes when mapping the six interaction landscapes:

| Target context | PDB | Ras chain | Partner chain | V7 interpretation |
|---|---|---:|---:|---|
| RAF1 | 6VJJ | A | B | canonical binder backbone + experimental partner |
| PIK3CG | 1HE8 | B | A | experimental Ras-homolog complex, transfer partner to canonical backbone |
| RALGDS | 1LFD | B | A | experimental Ras-homolog complex, transfer partner to canonical backbone |
| SOS1 | 1NVW | R | S | use the **active-site** Ras chain R; chain Q is the distal/allosteric Ras and is excluded |
| DARPin K27 | 5O2S | A | B | experimental Ras-homolog complex, transfer partner to canonical backbone |
| DARPin K55 | 5O2T | A | B | experimental Ras-homolog complex, transfer partner to canonical backbone |

For 1NVW this choice is structural, not outcome-based: the deposited ternary complex contains two Ras molecules; chain R is the Ras molecule at the SOS active site and chain Q occupies the distal allosteric site.

## Canonical binder

`6VJJ` chain `A` is the canonical fixed binder backbone for this KRAS assay family. The final V7 model receives the same canonical N/CA/C/O coordinates for KRAS in every eligible target context.

The other deposited Ras/HRAS chains are used **only** to estimate the rigid transform that places their partner onto the canonical KRAS coordinate frame. Their binder coordinates are never fed to a target-specific model arm after harmonization.

## Alignment procedure

1. Parse observed standard-amino-acid residues with a C-alpha atom from canonical 6VJJ:A and the selected Ras chain of the source complex.
2. Globally align the observed amino-acid sequences with deterministic Needleman-Wunsch scoring: match `+2`, mismatch `-1`, gap `-2`; ties are resolved deterministically in the implementation.
3. Define matched alignment pairs only where both residues have C-alpha coordinates and the amino-acid identity is identical.
4. For the rigid fit, use matched canonical residues whose **canonical author residue number is 1-166**, excluding the known Ras switch regions 25-40 and 58-76. These exclusions are fixed from Ras structural biology, not selected from assay outcomes.
5. Compute the least-squares Kabsch transform from the source Ras core C-alpha coordinates to canonical 6VJJ:A.
6. Apply that rigid transform to **partner-chain coordinates only**. Keep canonical 6VJJ:A untouched.

No flexible fitting, docking, target-specific backbone relaxation or outcome-guided pose choice is permitted in the primary harmonization gate.

## Predeclared structural eligibility thresholds

A target context passes only if all conditions hold:

- at least **110 identical core C-alpha pairs** are available for the rigid fit;
- core C-alpha RMSD after fitting is **<= 2.0 A**;
- the original complex has at least **5 Ras interface residues** using a 5.0 A heavy-atom contact definition;
- among source-interface Ras residues that map to canonical residues, at least **70% retain a 5.0 A heavy-atom contact** to the transformed partner (`contact_retention >= 0.70`);
- Jaccard similarity between the mapped original and harmonized 5.0 A interface-residue sets is **>= 0.55**;
- no transformed partner heavy atom lies within **1.5 A** of a canonical KRAS backbone N/CA/C/O atom (`severe_backbone_clashes == 0`).

These are feasibility/QC thresholds, not scientific success criteria. A failure excludes that target structure from the fixed-backbone structural experiment; it must not be rescued by relaxing thresholds after the result is known.

## Family-level requirement

The KRAS family component remains structurally eligible for the target-differential experiment only if **at least two distinct measured target contexts pass** this gate. If fewer than two pass, KRAS can remain a sequence-only or scalar-assay diagnostic but cannot train/test the primary target-geometry residual mechanism.

## Provenance rules

- Every downloaded source table and PDB file is SHA256-pinned.
- `6VJJ` is labeled `experimental_canonical_complex`.
- Transferred contexts are labeled `experimental_homolog_rigid_transfer_to_canonical_binder` rather than `experimental_native_complex`.
- The exact source/partner chain IDs and PDB hashes are logged in the V7 source pin artifact.
- Assay labels and model predictions are not read by the structure-gate implementation.

## Decision after this gate

Passing this gate only establishes that the KRAS source can be represented with a fixed binder backbone while retaining a plausible measured partner interface. It does **not** establish architectural novelty, target-specific prediction accuracy or binding improvement.