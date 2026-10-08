# V7 paired target-switch experimental structure gate result — 2026-10-08

**Status: `V7_EXPERIMENTAL_PAIRED_STRUCTURE_GATE_FAIL`. Novelty claim: NONE. Target-switch structure training: NOT AUTHORIZED.**

This result executes the structure protocol frozen in `docs/V7_TARGET_SWITCH_STRUCTURE_GATE_FREEZE_20261008.md`. It does not change any family threshold, protected-history exclusion, PR #5/#6 state, historical validation data, or the original final holdout.

## Score-blind RCSB co-occurrence upper bound

Before downloading coordinates or applying the stricter assembly/contact/RMSD rules, the project performed the cheapest logically necessary test: exact UniProt-accession co-occurrence in an RCSB PDB entry for each mutated-protein/partner pair in the already clean V7 IntAct sign-reversal cohort.

Input: **167** clean sign-reversal units representing **162** unique protein-partner pairs.

RCSB discovery result:

- unique protein-partner pairs queried: **162**
- pairs with at least one RCSB PDB entry containing both exact UniProt accessions: **20**
- sign-reversal units for which both the increasing-partner and decreasing-partner contexts have any PDB co-occurrence: **7**
- mutation/publication cases represented by those 7 units: **6**
- mutated-protein family components represented: **4**
- partner family components represented: **8**

Raw result: `results/v7_intact_structure_gate_20261008/rcsb_pair_upper_bound.json`

SHA256: `a55407df869bd6d72125ea76b33c2f8659fcb4b5a88a36cca019aefe978e767b`

## Why this is a definitive primary-gate failure

The frozen primary experimental structure gate required at least:

- **20** mutation/publication cases;
- **8** mutated-protein family components;
- **12** partner family components;
- plus a family-disjoint confirmation reserve.

The RCSB co-occurrence result is only an **optimistic upper bound**. It has **6 / 20 cases, 4 / 8 mutated families, and 8 / 12 partner families** before checking biological assembly, experimental method, resolution, residue mapping, direct interface contact, missing backbone atoms, or <=2 Å paired-backbone RMSD.

Every later physical filter can only remove cases; none can increase these counts. Therefore the frozen primary experimental paired-structure gate is mathematically impossible to pass from this cohort. Performing expensive coordinate downloads and contact/RMSD calculations would not change the decision.

## Scientific consequence

The V7 IntAct family gate remains a real positive data result: there is a broad, family-separated public signal for the same amino-acid substitution having different experimental interaction effects across partners.

What failed is specifically the requirement for **two experimentally deposited complex structures for the two partner contexts** at enough independent families to support the proposed fixed-backbone paired target-switch structural architecture.

Thus:

- do not claim the target-switch structural architecture is validated;
- do not relax the PDB/structure thresholds;
- do not count AlphaFold/ColabFold/AF3 predictions as if they were experimental complexes;
- preserve the 7 upper-bound units as descriptive structure-available examples only.

## Immediate continuation

The next route must be separately versioned. Two scientifically distinct possibilities remain:

1. a **modeled-structure target-switch gate**, with frozen confidence/consistency criteria and explicit predicted-structure provenance; or
2. a **sequence-only relational target-switch benchmark**, using the 87 clean family-screened same-study sign-reversal cases, while treating MIPPI/PLM-interact/SynFit and related methods as mandatory collision baselines.

Because broad partner-conditioned mutation prediction is already prior art, neither route is automatically novel. The exact-mechanism audit must now decide whether a *joint paired-context preference-shift operator* is genuinely distinct enough to justify implementation, or whether this project should reject it and search a still narrower mechanism.
