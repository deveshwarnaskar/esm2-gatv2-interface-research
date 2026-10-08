# V7 IntAct same-study sign-reversal family gate freeze — 2026-10-08

**Status: FROZEN BEFORE FAMILY-SCREEN OUTCOMES. Novelty claim: NONE. Model training: NOT AUTHORIZED.**

This protocol consumes only the already frozen IntAct audit at commit `66b8104` and fixes the sequence/family eligibility rules before the clean-family counts are computed.

## Frozen source and candidate definition

Input source: current IntAct mutation flat file SHA256
`4fb9438fe5686c2099afde0349b4e167c5ff5a6a8c1e861c5b95f4c041b963bd`.

Primary candidate pool: the **157 same-mutation + same-publication opposite-partner substitutions** recorded in
`results/v7_intact_partner_mutation_audit_20261008/same_publication_opposite_effect.json`.

For this first reproducible family gate:

- mutated protein must be a resolvable UniProtKB accession;
- both the increasing and decreasing partner must be resolvable UniProtKB accessions;
- no Ensembl-to-UniProt mapping is performed after seeing the outcome;
- canonical and explicit UniProt isoform accessions are retained as distinct source identities but homology-screened by sequence;
- qualitative IntAct direction labels are not converted to numeric affinity values.

A **sign-reversal unit** is one `(mutation, publication, increasing partner, decreasing partner)` quadruple. A mutation/publication case with multiple increasing and decreasing partners can therefore yield multiple units, but family counts are never mutation-row counts.

## Protected-history screen

Reuse the V6 frozen local BLOSUM62 rule without modification:

- local BLOSUM62 alignment;
- gap open `-10`, extension `-0.5`;
- whole-chain family: >=30% identity and >=80% coverage of both sequences;
- embedded-domain family: >=40% identity, >=40 aligned residues, >=80% shorter-sequence coverage and >=40% longer-sequence coverage;
- length-ratio prefilter `0.40`.

Protected anchors are the same historical/project anchors consumed by `screen_v6_assay_families.py`: historical train/validation/final records, post-release independent/future records, Dockground successor records, external V2 source records, and V5 clean external families.

A sign-reversal unit is **anchor-clean only if all three proteins** — mutated protein, increasing partner, decreasing partner — are anchor-clean under the frozen rule.

## Internal family definition

Construct transitive sequence-family components separately for:

1. mutated proteins;
2. interaction partners.

A model split is valid only if neither a mutated-protein component nor a partner component crosses train/development/confirmation partitions. This prevents a partner homolog from appearing on both sides even when the mutated proteins differ.

## Predeclared data gate

The sign-reversal route can advance to a frozen sequence-only diagnostic protocol only if all of the following hold:

1. at least **8 anchor-clean mutated-protein family components** contain at least one clean sign-reversal unit;
2. at least **12 anchor-clean partner family components** are represented across those units;
3. it is possible to reserve at least **3 mutated-protein family components** and **4 partner family components** for confirmation without reusing either family type in model selection;
4. at least **20 clean sign-reversal mutation/publication cases** remain after sequence resolution and protected-history screening.

These numbers are frozen before the screen. They are not lowered if the result is inconvenient.

Passing this gate does **not** prove architectural novelty or authorize a fixed-backbone structural model. It only establishes that a family-separated public interaction-specific sign-reversal benchmark is feasible.

## Structure gate remains separate

The eventual fixed-backbone design candidate additionally requires a separately frozen structure-provenance gate. IntAct itself does not supply a standardized complex backbone for every unit. Sequence-only partner-differential learning may be used as a diagnostic/control if this family gate passes, but no final structure-conditioned 20-AA architecture is promoted until structure provenance and the exact-mechanism collision audit also pass.

## No post-hoc changes

If the gate fails, commit the failure and move to the next source/mechanism. Do not add Ensembl mappings, loosen homology thresholds, remove protected anchors, or change the minimum component counts after seeing the screen outcome.
