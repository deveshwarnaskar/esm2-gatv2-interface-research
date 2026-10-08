# V7 paired target-switch experimental structure gate freeze — 2026-10-08

**Status: FROZEN BEFORE PDB/structure outcomes. Novelty claim: NONE. Target-switch architecture training: NOT AUTHORIZED.**

This gate is downstream of the passing, score-blind IntAct family screen recorded at commit `743cd0b`. It freezes structural eligibility before querying structure coverage for the clean sign-reversal units. It does not change the family thresholds, historical exclusion rules, PR #5/#6, or the original final holdout.

## Scientific question

The surviving conditional architecture question requires comparing how the amino-acid preference at the **same protein site and backbone** should change when the interaction partner changes. Therefore the primary structural cohort must support both partner contexts with experimentally observed complexes rather than silently substituting unrelated monomer models.

## Primary structure source

For the primary gate, only experimentally deposited PDB complexes are eligible.

- Discover candidates by exact UniProtKB accession mapping through RCSB/PDBe metadata.
- Both proteins in a PPI context must occur in the same deposited PDB entry/biological assembly.
- X-ray crystallography and cryo-EM are eligible; solution NMR may be retained only as a separately labeled provenance tier and does not count toward the primary gate.
- If an entry reports resolution, require resolution <= `4.0 Å`.
- Predicted AlphaFold/ColabFold/AF3 complexes do **not** count toward this primary gate. A modeled-complex route, if needed, must be separately frozen after this outcome is known.

## Per-context mapping requirements

For a mutation/protein/partner context to be structurally mapped:

1. the mutated protein and partner must map to explicit polymer chains/entities through UniProtKB accessions;
2. the mutated residue position must map unambiguously to an observed residue in the mutated-protein chain;
3. the mutation-site residue must have backbone atoms sufficient to define the local frame (`N`, `CA`, `C`); missing side chain is allowed because the core experiment changes amino-acid identity;
4. the partner chain must contain at least 40 resolved residues;
5. the mutation site must be a direct interface-proximal site in the deposited complex: minimum heavy-atom distance from the mutation-site residue to the partner <= `8.0 Å`.

No mutation is included merely because the two UniProt accessions occur somewhere in the same PDB entry if they are not in the same physical assembly/contact context.

## Paired target-switch requirement

A sign-reversal unit `(mutation, publication, partner_up, partner_down)` is structurally eligible only if **both** PPI contexts satisfy the per-context requirements above.

To preserve the fixed-backbone interpretation, the mapped mutated-protein chains from the two complexes must additionally satisfy:

- at least 40 mutually mapped CA residues;
- >=80% coverage of the shorter mutually mappable mutated-protein segment;
- CA RMSD <= `2.0 Å` after rigid alignment on the mutually mapped backbone.

The exact mutation site must correspond to the same UniProt residue in both contexts. The design experiment will use one nominated backbone only after this gate; the second structure is evidence that switching the partner does not require a grossly different mutated-protein fold.

## Family independence

Use the already frozen V7 mutation-family and partner-family assignments. Do not recompute families using structural outcomes.

A primary structurally eligible unit remains eligible only if it was anchor-clean in the family screen. Any train/development/confirmation split must keep both mutation-family and partner-family components disjoint.

## Predeclared primary structural gate

The experimental paired-structure route advances to an architecture freeze only if all conditions hold:

1. at least **8 clean mutated-protein family components** contain >=1 paired structurally eligible sign-reversal unit;
2. at least **12 clean partner family components** are represented;
3. at least **20 clean mutation/publication cases** have >=1 paired structurally eligible unit;
4. a completely family-disjoint confirmation reserve with >=3 mutated-protein family components and >=4 partner family components is feasible while leaving >=5 and >=8 respectively for training/development.

These thresholds are frozen before structure discovery and are not lowered after viewing coverage.

## If the primary gate fails

Commit the exact failure and reasons. Do not reinterpret monomer structures as complexes, do not relax the interface distance/RMSD thresholds, and do not count predicted complexes as experimental.

The next route is then a separately versioned **modeled-structure gate** with predeclared confidence and consistency rules, or a sequence-only sign-reversal benchmark. Neither may overwrite the experimental primary result.

## What passing would and would not mean

Passing would establish that the paired target-switch mechanism is structurally testable on independent families. It would **not** establish novelty or model success. The exact prior-art audit for a jointly encoded paired target-switch operator must still pass before any final architecture is frozen.
