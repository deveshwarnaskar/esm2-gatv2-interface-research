#!/usr/bin/env python3
"""Freeze a V14 mechanism-smoke split using only diagnosis TRAIN records."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from interface_esm.data.dataset import canonical_json, digest, write_manifest

EXPECTED_PARENT = "446644d3018ddb0089e04e7c32218625a8e8eec178d049b0316e9e2b8b4fe25f"
SPLIT_SEED = "v14-smoke-20261008"
VAL_FRACTION = 0.20


class UnionFind:
    def __init__(self, items):
        self.parent = {x: x for x in items}

    def find(self, x):
        p = self.parent[x]
        if p != x:
            self.parent[x] = self.find(p)
        return self.parent[x]

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if ra < rb:
                self.parent[rb] = ra
            else:
                self.parent[ra] = rb


def leakage_keys(record):
    keys = [
        ("pdb", record["pdb_id"].lower()),
        ("cluster", record["cluster_id"]),
    ]
    keys.extend(("hash", x) for x in record["source_hashes"])
    keys.extend(("sequence", record[role]["sequence"]) for role in ("target", "binder"))
    keys.extend(("homology", x) for x in record["homology_groups"])
    return keys


def load_parent(path: Path):
    raw = gzip.open(path, "rt", encoding="utf-8").read() if path.suffix == ".gz" else path.read_text()
    doc = json.loads(raw)
    if digest(doc["payload"]) != doc["sha256"]:
        raise ValueError("Parent manifest checksum mismatch")
    if doc["sha256"] != EXPECTED_PARENT:
        raise ValueError("Unexpected parent manifest")
    return doc


def freeze(parent_path: Path, output_path: Path):
    doc = load_parent(parent_path)
    source = [r for r in doc["payload"]["records"] if r["split"] == "train"]
    if len(source) != 292:
        raise ValueError(f"Expected 292 diagnosis-train records, got {len(source)}")

    uf = UnionFind([r["example_id"] for r in source])
    owner = {}
    for r in source:
        rid = r["example_id"]
        for key in leakage_keys(r):
            if key in owner:
                uf.union(rid, owner[key])
            else:
                owner[key] = rid

    components = defaultdict(list)
    for r in source:
        components[uf.find(r["example_id"])].append(r)
    comps = list(components.values())
    for comp in comps:
        comp.sort(key=lambda r: r["example_id"])
    comps.sort(key=lambda comp: hashlib.sha256(
        f"{SPLIT_SEED}|{comp[0]['example_id']}".encode()).hexdigest())

    target_val = round(len(source) * VAL_FRACTION)
    val_comps, train_comps, val_count = [], [], 0
    for comp in comps:
        if val_count < target_val:
            val_comps.append(comp)
            val_count += len(comp)
        else:
            train_comps.append(comp)
    if not train_comps or not val_comps:
        raise ValueError("Degenerate nested split")

    frozen = []
    for split, group in (("val", val_comps), ("train", train_comps)):
        for comp in group:
            for r in comp:
                x = json.loads(json.dumps(r))
                x["split"] = split
                frozen.append(x)

    metadata = {
        "purpose": "V14 development-only mechanism smoke; not independent evidence",
        "parent_manifest_sha256": EXPECTED_PARENT,
        "source_parent_split": "train",
        "parent_train_records_used": len(source),
        "parent_validation_records_used": 0,
        "parent_test_records_used": 0,
        "original_final_holdout_scored": False,
        "split_seed": SPLIT_SEED,
        "requested_validation_fraction": VAL_FRACTION,
        "connected_components": len(comps),
        "component_key_families": ["pdb", "cluster", "source_hash", "exact_sequence", "homology_group"],
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists():
        raise FileExistsError(output_path)
    sha = write_manifest(frozen, output_path, metadata=metadata)
    counts = {s: sum(r["split"] == s for r in frozen) for s in ("train", "val", "test")}
    summary = {
        "schema_version": 1,
        "manifest_sha256": sha,
        "parent_manifest_sha256": EXPECTED_PARENT,
        "counts": counts,
        "connected_components": len(comps),
        "largest_component": max(len(c) for c in comps),
        "validation_components": len(val_comps),
        "training_components": len(train_comps),
        "protected_parent_validation_or_test_used": False,
    }
    summary_path = output_path.with_name("summary.json")
    summary_path.write_text(canonical_json(summary) + "\n", encoding="utf-8")
    return summary


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--parent", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    print(json.dumps(freeze(Path(a.parent), Path(a.output)), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
