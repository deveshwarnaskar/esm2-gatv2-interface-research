# V3 non-immunoglobulin designed-binder source inventory

Status: **9/9 source records pass source-level chain/contact/backbone checks; family independence not yet tested.**

The V3 protocol is frozen in `docs/EXTERNAL_BINDER_SOURCE_GATE_V3_20261006.md`. The nine records come from three primary publications with experimentally determined target-binder complex coordinates. Source-level selection is score-blind and uses only RCSB coordinates and publication-defined binder/target semantics.

Deterministic duplicate-copy selection maximizes interchain heavy-atom pairs within 5 A among only the source-declared equivalent target/binder copies; ties are lexicographic. Selected pairs are recorded in `source_inventory.json` together with PDB SHA256 hashes, exact residue IDs and sequences.

Observed source-level result:
- declared records: 9
- parsed records: 9
- source eligible: 9
- source rejected: 0
- all selected target and binder residues have N/CA/C/O

This is not family clearance, pose clearance, a baseline result, binding improvement or novelty evidence.
