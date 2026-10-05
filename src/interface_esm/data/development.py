"""Derive an exploratory development manifest solely from frozen training records.

The original validation and final-test records are omitted entirely. Components
are connected through diagnostic component, cluster, PDB, homology groups, source
hashes, and exact chain sequences. This is a deterministic split, not independent
confirmation.
"""
import argparse
from collections import defaultdict
from copy import deepcopy
import gzip
import hashlib
import json
from pathlib import Path


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def read_frozen(path):
    path = Path(path)
    raw = gzip.open(path, "rt").read() if path.suffix == ".gz" else path.read_text()
    document = json.loads(raw)
    payload = document["payload"]
    if payload["schema_version"] != 1 or digest(payload) != document["sha256"]:
        raise ValueError("Frozen manifest checksum/schema mismatch")
    return document


def derive(document, *, seed=20260929, fraction=0.2):
    if not 0 < fraction < 0.5:
        raise ValueError("Development fraction must be between zero and one half")
    records = [deepcopy(r) for r in document["payload"]["records"] if r["split"] == "train"]
    if not records:
        raise ValueError("No original training examples")
    parent = list(range(len(records)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        a, b = root(i), root(j)
        parent[max(a, b)] = min(a, b)

    owners = {}
    for i, record in enumerate(records):
        keys = [("pdb", record["pdb_id"].lower()),
                ("cluster", record["cluster_id"])]
        keys += [("homology", x) for x in record["homology_groups"]]
        keys += [("hash", x) for x in record["source_hashes"]]
        keys += [("sequence", record[role]["sequence"]) for role in ("target", "binder")]
        component = record["provenance"].get("diagnostic_component")
        if component is not None:
            keys.append(("component", component))
        for key in keys:
            if key in owners:
                union(i, owners[key])
            else:
                owners[key] = i
    groups = defaultdict(list)
    for i, record in enumerate(records):
        groups[root(i)].append(record)
    components = list(groups.values())
    components.sort(key=lambda group: (
        digest([seed, sorted(r["example_id"] for r in group)]),
        sorted(r["example_id"] for r in group)[0]))
    target = round(len(records) * fraction)
    selected = set()
    count = 0
    for group in components:
        if count < target:
            selected.update(r["example_id"] for r in group)
            count += len(group)
    if not selected or len(selected) == len(records):
        raise ValueError("Insufficient independent components for inner development")
    for record in records:
        record["split"] = "val" if record["example_id"] in selected else "train"
    records.sort(key=lambda r: r["example_id"])
    counts = {"train": len(records) - len(selected), "val": len(selected)}
    payload = {"schema_version": 1, "metadata": {
        "purpose": "exploratory train-derived development; old validation/test excluded",
        "parent_manifest_sha256": document["sha256"],
        "seed": seed, "fraction": fraction, "component_count": len(components),
        "counts": counts,
    }, "records": records}
    output = {"payload": payload, "sha256": digest(payload)}
    audit = {"parent_sha256": document["sha256"], "derived_sha256": output["sha256"],
             "seed": seed, "fraction": fraction, "counts": counts,
             "component_count": len(components),
             "development_ids": sorted(selected),
             "original_val_test_ids_in_output": sorted(
                 r["example_id"] for r in records if r["example_id"] not in {
                     x["example_id"] for x in document["payload"]["records"]
                     if x["split"] == "train"})}
    assert not audit["original_val_test_ids_in_output"]
    return output, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--audit", required=True)
    parser.add_argument("--seed", type=int, default=20260929)
    parser.add_argument("--fraction", type=float, default=0.2)
    args = parser.parse_args()
    document, audit = derive(read_frozen(args.manifest), seed=args.seed,
                             fraction=args.fraction)
    for name, value in ((args.output, document), (args.audit, audit)):
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x") as stream:
            stream.write(canonical(value) + "\n")
    print(canonical({k: audit[k] for k in ("parent_sha256", "derived_sha256",
                                            "counts", "component_count")}))


if __name__ == "__main__":
    main()
