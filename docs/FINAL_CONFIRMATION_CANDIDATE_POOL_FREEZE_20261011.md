# Final confirmation candidate-pool freeze — 2026-10-11

**STATUS: FROZEN BEFORE ANY FINAL TARGET OUTCOME IS READ. Protected original PINDER test remains sealed.**

The final development method is already fixed as V49 RA-SACT. This checkpoint freezes a bounded search for a task-compatible external confirmation family; it is not architecture selection.

## Bounded candidate pool

Exactly two public collections are considered for the present evidence-closure cycle, in this order:

1. BindingGYM, Zenodo `10.5281/zenodo.12514160`.
2. Rockefeller SARS-CoV-2 RBD monoclonal-antibody escape DMS, repository `jbloomlab/SARS-CoV-2-RBD_MAP_Rockefeller`, release commit `5cda2577fe4245040aef629f57a064124da2bc20`.

BindingGYM has already failed the frozen exact-same-mutable-sequence / at-least-three-context metadata criterion without opening outcomes. The Rockefeller collection is therefore the final candidate to qualify. If it fails the previously frozen qualification rules, the current study records `FINAL_CONFIRMATION_ABORT_INTEGRITY_NO_COMPATIBLE_HOLDOUT`. No third collection is searched in this evidence-closure cycle and no threshold is relaxed.

## Rockefeller outcome-blind qualification contract

Before any antibody-escape outcome is read, require all of the following:

- one exact RBD reference library shared by at least three monoclonal-antibody contexts;
- at least 200 designed canonical single-amino-acid mutation identities shared by design across those contexts;
- at least three distinct partner/antibody amino-acid representations recoverable from source structures without assay outcomes;
- source pinned to Rockefeller commit `5cda2577fe4245040aef629f57a064124da2bc20`;
- the library-design table pinned to `jbloomlab/SARS-CoV-2-RBD_DMS` commit `14a3beb05df714e9881685871852b825d79d1b9c` plus content SHA-256;
- no exact publication/data object from this Rockefeller panel previously scored anywhere in the project;
- no target outcome inspected during qualification.

The seven prespecified monoclonal-antibody contexts are the `Rockefeller_antibodies` conditions from the pinned source: `C105`, `LY-CoV016`, `C144`, `C002`, `C121`, `C135`, `C110`.

If all seven qualify, choose the protected target context by lexicographically ascending SHA-256 of the UTF-8 antibody identifier and take the first item. This rule selects **C144** from identifiers alone. The other six become source contexts. This target choice is frozen before any C144 escape value is read.

Partner sequence representation for the V49 sequence-distance channel is also frozen outcome-blind: use the pinned representative PDB listed by the source structural-annotation config, recover SEQRES amino-acid sequences for the source-declared ligand chains, deduplicate repeated Fab copies by exact sequence, sort the unique ligand-chain sequences by SHA-256, and concatenate them without a separator. Exactly two unique canonical ligand-chain sequences are required per antibody; otherwise qualification aborts.

The qualification probe may read source configuration files, the wildtype sequence, PDB sequence records, and the codon-variant library design. It must not download or inspect escape-score result tables.
