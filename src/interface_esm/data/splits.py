"""PURPOSE: Fail closed on known leakage across supplied dataset splits.
INPUT: PinderPair records and externally computed chain homology groups by ID.
OUTPUT: None on success; ValueError identifying duplicate/leaking records.
SHAPES: Two homology group strings per complex (target, binder); no tensors.
MATH: For every identity key k, the set of split labels containing k has size <=1.
PREREQUISITES: Train/validation/test independence, sequence homology, dictionaries.
REFERENCES: PINDER splitting/clustering: https://github.com/pinder-org/pinder
MMseqs2 sequence clustering: https://github.com/soedinglab/MMseqs2
This validates supplied assignments, not their clustering quality or structural
similarity. PINDER docking splits alone are not proof of design-task independence.
"""
def validate_splits(pairs, homology_groups):
    """Check IDs, PDBs, hashes, exact sequences, official and chain clusters.

    Chain group IDs share one namespace across target/binder roles, so swapping
    chains cannot evade detection. Diagnostic fixtures cannot enter benchmarks.
    """
    owners, ids = {}, set()
    if not pairs:
        raise ValueError("Empty dataset")
    for pair in pairs:
        if pair.example_id in ids:
            raise ValueError("Duplicate example ID")
        ids.add(pair.example_id)
        if pair.split not in {"train", "val", "test"} or not pair.cluster_id:
            raise ValueError("Official split and cluster required; diagnostic input excluded")
        groups = homology_groups.get(pair.example_id, ())
        if len(groups) != 2 or any(not isinstance(g, str) or not g.strip() or g == "unassigned" for g in groups):
            raise ValueError("Two external homology groups required")
        keys = [("pdb", pair.pdb_id.lower()), ("cluster", pair.cluster_id)]
        keys += [("hash", h) for h in pair.source_hashes]
        keys += [("sequence", c.sequence) for c in (pair.target, pair.binder)]
        keys += [("homology", g) for g in groups]
        for key in keys:
            if key in owners and owners[key] != pair.split:
                raise ValueError(f"Cross-split leakage: {key[0]}")
            owners[key] = pair.split
