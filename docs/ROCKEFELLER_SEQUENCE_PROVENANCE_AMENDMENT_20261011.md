# Rockefeller partner-sequence provenance amendment — 2026-10-11

**STATUS: OUTCOME-BLIND SOURCE-PROVENANCE AMENDMENT. No antibody escape value has been read.**

The first Rockefeller qualification workflow (`38079415858`) failed before producing any scientific score because the repository-modified coordinate file `7c01_single.pdb` does not contain `SEQRES` records for the declared CB6/LY-CoV016 ligand chains. The workflow had already downloaded only source configuration, structure files and library design; it had not downloaded any escape-score table. The failure message was `LY-CoV016: ligand chain H missing SEQRES in 7c01_single.pdb`.

This is a source-format/provenance defect, not a qualification result and not a model-performance result. The exact same PDB entries declared by the Rockefeller source remain fixed.

Before rerunning and before any target outcome access, partner sequence recovery is amended to use the **official RCSB polymer FASTA for the same declared PDB entry** rather than requiring the repository coordinate file itself to carry `SEQRES` lines. For `7c01_single.pdb`, the corresponding entry is `7C01`; all other entries retain their source-declared PDB IDs. The official FASTA provides the deposited polymer/entity sequence and explicit antibody-chain identity, including CB6 heavy and light chains for 7C01.

For each context, the workflow must select exactly the two unique antibody polymer sequences whose RCSB FASTA header contains the frozen antibody identifier (CB6 for `LY-CoV016`, otherwise the antibody name), sort those two sequences by SHA-256, and concatenate them without a separator. Exactly two canonical sequences are required; failure remains an integrity abort. No sequence choice may depend on an assay outcome.

Nothing else changes: seven contexts, exact mutable RBD, ≥200 common designed single substitutions, source/library commits, deterministic C144 target rule, V49 architecture, gates, metrics and protected-holdout policy are unchanged.
