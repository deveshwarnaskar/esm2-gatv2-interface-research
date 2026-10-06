# V5 independent-binder competing-pose gate — frozen before docking — 2026-10-06

Status: **PROSPECTIVE PHYSICAL GATE FROZEN. NO POSE GENERATED UNDER THIS GATE YET. NOVELTY CLAIM: NONE.**

V5 passed the independent family/domain gate with 10 clean records in 9 transitive family components. This document freezes one representative, one docking protocol, physical thresholds, deterministic pose selection and the minimum cohort size before any new docking output or sequence-model score is inspected.

## Frozen family representatives

Choose exactly one structure per clean transitive family before docking. The representative is the lexicographically smallest PDB ID within that clean family. The nine frozen representatives are:

`22XC`, `7N3T`, `7ZRV`, `8SK7`, `9DIS`, `9DNN`, `9HAC`, `9HAD`, `9S83`.

`7ZSS` is the same clean transitive family as `7ZRV` and is not an alternate rescue candidate if `7ZRV` fails. No family representative may be replaced after docking outcomes are known.

## Native target/binder definition

- Use the exact experimental RCSB coordinate bytes already frozen in the V3/V4/V5 source ledgers.
- Binder is the previously frozen binder chain/entity.
- For V4-locked records, use the already frozen target chain mapping.
- For V5 records with duplicated crystallographic target copies, retain only target auth chains having at least one <=5 A heavy-atom contact to the frozen binder copy; if multiple copies of one target entity contact the binder, choose the copy with the greatest <=5 A heavy-atom pair count, tie lexicographically. Every target entity canonical sequence remains part of the family screen even when a noncontacting duplicate crystallographic copy is omitted from docking.
- The native binder and selected target chains must have complete N/CA/C/O on all residues used by the protocol. Missing or ambiguous mapping rejects the representative; no chain swap or residue repair is allowed.

## Frozen design positions

Define design positions once from the native experimental complex only. A binder residue is designable iff it has both:

1. at least one target C-alpha within 8.0 A; and
2. at least one target heavy atom within 5.0 A.

These residue IDs are frozen and reused unchanged for every generated pose, null control and later baseline. No position may be dropped after seeing docking/model outcomes.

## Docking generator

Use official LightDock `1.0.0rc2`, independently of sequence-model outputs:

- receptor = frozen native target chain group;
- ligand = unchanged frozen native binder chain;
- site-informed restraints = the three target residues and three binder residues with highest native 8 A C-alpha interface degree; ties by residue order;
- 10 swarms x 30 glowworms x 20 optimization steps;
- scoring = `fastdfire`;
- seed = `49317`;
- CPU cores = 2;
- audit all 30 generated poses from swarm 0; preserve every generated pose, source file, setup file, ranking and hash.

This is a hard-decoy feasibility search, not a blind docking benchmark and not an architecture contribution.

## Frozen competing-pose eligibility

A generated G- is eligible only when all conditions pass after rigidly aligning the generated target back to its native target coordinates:

1. target and binder sequences/residue order are identical to native and every design position has complete N/CA/C/O;
2. target internal C-alpha RMSD <=0.5 A and binder internal C-alpha RMSD <=0.5 A after separate rigid alignment, confirming rigid-body preservation;
3. **100% of frozen design positions** retain >=1 target C-alpha within 8.0 A;
4. total target-binder C-alpha edge count at 8.0 A is 0.5x–2.0x native;
5. >=80% of frozen design positions retain >=1 target heavy-atom contact within 5.0 A;
6. total target-binder heavy-atom residue-pair contact count at 5.0 A is 0.5x–2.0x native;
7. zero interchain heavy-atom pairs are closer than 2.2 A;
8. binder C-alpha RMSD from native in the fixed target frame is >=4.0 A;
9. contacted target-residue sets differ from native at >=50% of frozen design positions.

No threshold is relaxed if no pose passes. G- selection is the lowest LightDock pose serial in swarm 0 satisfying all gates; no docking score or sequence-model output breaks ties.

## No-contact control

G0 is generated separately by translating the unchanged native binder 50 A along the target-centroid -> binder-centroid vector. It must have zero 8 A target contacts at every frozen design position. G0 is a dissociation/no-contact control, not a competing pose.

## Family-level decision

At least **5 of the 9 frozen independent family representatives** must yield one eligible G- under this unchanged protocol. Fewer than five closes the external competing-pose gate and blocks matched sequence-baseline claims on this cohort. The failed families and all failed poses remain reported.

If >=5 families pass, freeze a development/confirmation partition by deterministic family hash before any ProteinMPNN/LigandMPNN score: lowest two family hashes = development; all remaining passing families = confirmation. No architecture is trained or selected by this data engine.
