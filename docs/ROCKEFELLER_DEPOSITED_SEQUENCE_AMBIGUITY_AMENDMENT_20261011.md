# Rockefeller deposited-sequence ambiguity amendment — 2026-10-11

**STATUS: OUTCOME-BLIND PROVENANCE REPAIR. No antibody-escape outcome has been downloaded or read.**

The second Rockefeller qualification attempt (`38079588779`) again failed before scoring. All source/config/library-design downloads succeeded, but the official RCSB polymer FASTA for C105/6XCN contains one deposited `X`/unknown residue in the C105 heavy chain, so the prior canonical-only parser stopped at `C105: noncanonical ligand sequence`.

This is a documented property of the deposited C105 structure rather than missing partner identity. RCSB identifies separate C105 Fab heavy and light polymer entities for 6XCN; the corresponding C105 heavy sequence includes one `UNK` position in the deposited polymer sequence. The project will **not guess or impute an amino acid** at that position.

Before any Rockefeller escape outcome is accessed, the partner-sequence contract is amended narrowly:

- preserve the exact RCSB polymer sequence bytes after whitespace removal and upper-casing;
- allow canonical amino-acid letters plus the standard ambiguity symbol `X`;
- permit at most **one `X` in the complete concatenated antibody representation for a context**;
- permit no other noncanonical symbol;
- keep normalized unit-cost Levenshtein distance unchanged, treating `X` as the literal deposited symbol;
- record the unknown-count and sequence SHA-256 for every context in the qualification artifact;
- retain the requirement for exactly two unique antibody polymer sequences and seven distinct partner representations.

This does not alter the mutable RBD library, candidate family, target-selection rule, calibration budget, metric, threshold, sequence-distance formula, or any observed model result. It is preferable to fabricating a residue identity. If any context contains more than one `X` or another noncanonical symbol, qualification fails under the bounded-pool stop rule.
