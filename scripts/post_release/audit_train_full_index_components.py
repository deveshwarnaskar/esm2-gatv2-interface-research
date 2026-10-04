"""Transitive official-key/UniProt exclusion across the pinned full PINDER index.

Metadata only. This is a leakage screen, not a proof of remote homology or a
model evaluation. Original validation/final sequence labels and scores are not
read; their official keys already appear in the historical exclusion catalog.
"""
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import pyarrow.parquet as pq
from interface_esm.data.cohort import COLUMNS, INDEX_SHA, row_keys
from interface_esm.data.dataset import canonical_json, digest


def known(value):
    return isinstance(value, str) and value.strip() and value.strip().upper() not in {
        "UNDEFINED", "UNKNOWN", "NA", "N/A", "NONE"
    }


def keys(row):
    out = row_keys(row)
    out.update(("uniprot", row[k]) for k in ("uniprot_R", "uniprot_L") if known(row.get(k)))
    return sorted(out)


class Union:
    def __init__(self):
        self.parent = {}
        self.rank = {}

    def find(self, key):
        if key not in self.parent:
            self.parent[key] = key
            self.rank[key] = 0
        while self.parent[key] != key:
            self.parent[key] = self.parent[self.parent[key]]
            key = self.parent[key]
        return key

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a == b:
            return
        if self.rank[a] < self.rank[b]:
            a, b = b, a
        self.parent[b] = a
        if self.rank[a] == self.rank[b]:
            self.rank[a] += 1

    def connect(self, items):
        if items:
            first = items[0]
            self.find(first)
            for item in items[1:]:
                self.union(first, item)


def run(index_path, history_path, future_path, sequence_path, atom_path, output):
    index = Path(index_path)
    h = hashlib.sha256()
    with index.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            h.update(chunk)
    assert h.hexdigest() == INDEX_SHA
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    sequence = json.loads(Path(sequence_path).read_text())
    atom = json.loads(Path(atom_path).read_text())
    assert sequence["sha256"] == "5fef87a65917626a4ef14d4f5c5d12279b1271c5c59899cbe3512a89399996a4"
    assert atom["sha256"] == "048588614a888115b703dd4f0d5458efff782986ae2318ba90969b1cb81d4d21"
    assert history["sha256"] == sequence["historical_sha256"]
    assert future["sha256"] == sequence["future_manifest_sha256"]
    candidates = {e["official_row"]["id"]: e["official_row"] for e in sequence["representatives"]}
    assert set(candidates) == {r["id"] for r in atom["rows"]}
    seen = set()
    graph = Union()
    count = 0
    for batch in pq.ParquetFile(index).iter_batches(batch_size=8192, columns=COLUMNS):
        for row in batch.to_pylist():
            graph.connect(keys(row))
            if row["id"] in candidates:
                if row != candidates[row["id"]]:
                    raise ValueError("candidate official row differs from pinned index")
                seen.add(row["id"])
            count += 1
        if count // 200000 != (count - len(batch)) // 200000:
            print("full-index rows", count, flush=True)
    if seen != set(candidates):
        raise ValueError(f"missing {len(set(candidates)-seen)} fixed candidates in index")
    anchors = defaultdict(set)
    for r in history["records"]:
        old = r["official_row"]
        graph.connect(keys(old))
        for key in keys(old):
            anchors[key].add(r.get("id", r["pdb_id"]))
    for r in future["payload"]["records"]:
        graph.find(("pdb", r["pdb_id"].lower()))
        anchors[("pdb", r["pdb_id"].lower())].add("future:" + r["example_id"])
    blocked_roots = defaultdict(set)
    for key, ids in anchors.items():
        blocked_roots[graph.find(key)].update(ids)
    groups = defaultdict(list)
    for id_, row in candidates.items():
        representative_keys = keys(row)
        if not representative_keys:
            raise ValueError("candidate has no component keys")
        roots = {graph.find(k) for k in representative_keys}
        if len(roots) != 1:
            raise ValueError("candidate row keys did not connect")
        groups[next(iter(roots))].append(id_)
    status = {r["id"]: r["status"] for r in atom["rows"]}
    rows = []
    for root, ids in groups.items():
        ids = sorted(ids)
        old = sorted(blocked_roots.get(root, set()))
        viable = sorted(id_ for id_ in ids if status[id_] == "viable_experimental_atoms")
        rows.append({"candidate_ids": ids, "atom_viable_ids": viable,
                     "historical_anchor_count": len(old), "historical_anchor_ids": old[:20],
                     "blocked": bool(old),
                     "group_digest": digest(ids)})
    rows.sort(key=lambda r: r["candidate_ids"])
    survivor = [r for r in rows if not r["blocked"] and r["atom_viable_ids"]]
    result = {"schema": 1, "score_blind": True, "index_sha256": INDEX_SHA,
              "historical_sha256": history["sha256"], "future_manifest_sha256": future["sha256"],
              "sequence_screen_sha256": sequence["sha256"], "atom_screen_sha256": atom["sha256"],
              "full_index_rows": count, "unique_graph_keys": len(graph.parent),
              "candidate_representatives": len(candidates), "transitive_groups": len(groups),
              "blocked_groups": sum(r["blocked"] for r in rows),
              "unblocked_atom_viable_groups": len(survivor),
              "candidate_rows": rows,
              "surviving_atom_viable_ids": sorted(id_ for r in survivor for id_ in r["atom_viable_ids"]),
              "limitations": ["official PINDER cluster/PDB/UniProt transitive links only",
                              "observed sequence homology screen applies to fixed first 120 candidates",
                              "remote and structural homology may still remain",
                              "no model scores or original validation/final residue labels used"]}
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    print("full-index groups", len(groups), "blocked", result["blocked_groups"],
          "atom-viable survivors", result["unblocked_atom_viable_groups"], result["sha256"], flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    for name in ("index", "history", "future", "sequence", "atom", "output"):
        p.add_argument(name)
    a = p.parse_args()
    run(a.index, a.history, a.future, a.sequence, a.atom, a.output)
