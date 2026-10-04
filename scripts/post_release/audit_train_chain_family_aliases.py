"""Full-index per-chain family alias audit without joining unrelated partners.

Only a chain's official cluster and UniProt accession are unioned. The two
partners in a PDB complex do not become homologs by co-occurrence. Exact PDB
and interface cluster IDs remain direct historical exclusions.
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


def partner(row, role):
    out = []
    cluster = row.get("cluster_id_" + role)
    uniprot = row.get("uniprot_" + role)
    if known(cluster):
        out.append(("cluster", cluster))
    if known(uniprot):
        out.append(("uniprot", uniprot))
    return out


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
            self.find(items[0])
            for key in items[1:]:
                self.union(items[0], key)


def direct(row):
    return {key for key in row_keys(row) if key[0] in {"pdb", "interface"}}


def run(index_path, history_path, future_path, sequence_path, atom_path, output):
    h = hashlib.sha256()
    with Path(index_path).open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            h.update(chunk)
    assert h.hexdigest() == INDEX_SHA
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    sequence = json.loads(Path(sequence_path).read_text())
    atom = json.loads(Path(atom_path).read_text())
    assert digest({k: v for k, v in sequence.items() if k != "sha256"}) == sequence["sha256"]
    assert digest({k: v for k, v in atom.items() if k != "sha256"}) == atom["sha256"]
    old_sha = "9e65acc102372e132156d76757af3178a129ebc3f393fe890a39d8eb70862968"
    broad_sha = "a6eb9cc96da488e002eb3497df20be62d43399370da78017843463516632e760"
    if sequence["source_inventory_sha256"] == broad_sha:
        assert sequence["sampled_first"] == 145 and sequence["sample_bound"] == 400
    else:
        assert sequence["source_inventory_sha256"] == old_sha
        assert sequence["sampled_first"] in (120, 400)
    assert history["sha256"] == sequence["historical_sha256"]
    assert future["sha256"] == sequence["future_manifest_sha256"]
    candidates = {e["official_row"]["id"]: e["official_row"] for e in sequence["representatives"]}
    assert set(candidates) == {r["id"] for r in atom["rows"]}
    graph = Union()
    seen = set()
    count = 0
    for batch in pq.ParquetFile(index_path).iter_batches(batch_size=8192, columns=COLUMNS):
        for row in batch.to_pylist():
            for role in ("R", "L"):
                graph.connect(partner(row, role))
            if row["id"] in candidates:
                if row != candidates[row["id"]]:
                    raise ValueError("candidate official row differs from pinned index")
                seen.add(row["id"])
            count += 1
        if count // 200000 != (count - len(batch)) // 200000:
            print("family-alias rows", count, flush=True)
    if seen != set(candidates):
        raise ValueError("candidate missing from full index")
    old_by_root = defaultdict(set)
    old_direct = defaultdict(set)
    for r in history["records"]:
        old = r["official_row"]
        name = r.get("id", r["pdb_id"])
        for role in ("R", "L"):
            keys = partner(old, role)
            graph.connect(keys)
            for key in keys:
                old_by_root[graph.find(key)].add(name)
        for key in direct(old):
            old_direct[key].add(name)
    for r in future["payload"]["records"]:
        old_direct[("pdb", r["pdb_id"].lower())].add("future:" + r["example_id"])
    # Historic roots are evaluated only after all graph unions are complete.
    anchors = defaultdict(set)
    for root, ids in old_by_root.items():
        anchors[graph.find(root)].update(ids)
    candidate_roots = {}
    direct_reasons = {}
    family_reasons = {}
    for id_, row in candidates.items():
        roots = []
        for role in ("R", "L"):
            pkeys = partner(row, role)
            if not pkeys:
                raise ValueError("candidate chain has neither cluster nor UniProt")
            found = {graph.find(k) for k in pkeys}
            if len(found) != 1:
                raise ValueError("candidate chain aliases did not connect")
            roots.append(next(iter(found)))
        candidate_roots[id_] = roots
        direct_reasons[id_] = sorted(set().union(*(old_direct[k] for k in direct(row))))
        family_reasons[id_] = sorted(set().union(*(anchors.get(root, set()) for root in roots)))
    ids = list(candidates)
    index_by_id = {id_: i for i, id_ in enumerate(ids)}
    p = list(range(len(ids)))
    def find(i):
        while p[i] != i:
            p[i] = p[p[i]]
            i = p[i]
        return i
    seen_key = {}
    for id_ in ids:
        i = index_by_id[id_]
        for key in [("family", root) for root in candidate_roots[id_]] + sorted(direct(candidates[id_])):
            if key in seen_key:
                p[find(i)] = find(seen_key[key])
            else:
                seen_key[key] = i
    groups = defaultdict(list)
    for id_ in ids:
        groups[find(index_by_id[id_])].append(id_)
    atom_status = {r["id"]: r["status"] for r in atom["rows"]}
    rows = []
    for member_ids in groups.values():
        member_ids = sorted(member_ids)
        old_family = sorted({a for id_ in member_ids for a in family_reasons[id_]})
        old_exact = sorted({a for id_ in member_ids for a in direct_reasons[id_]})
        viable = [id_ for id_ in member_ids if atom_status[id_] == "viable_experimental_atoms"]
        rows.append({"candidate_ids": member_ids, "atom_viable_ids": viable,
                     "blocked_by_chain_alias": bool(old_family), "blocked_by_direct_key": bool(old_exact),
                     "chain_alias_anchor_count": len(old_family), "direct_anchor_count": len(old_exact),
                     "example_anchor_ids": (old_family + old_exact)[:20],
                     "group_digest": digest(member_ids)})
    rows.sort(key=lambda r: r["candidate_ids"])
    survivors = [r for r in rows if not r["blocked_by_chain_alias"] and not r["blocked_by_direct_key"] and r["atom_viable_ids"]]
    result = {"schema": 1, "score_blind": True, "index_sha256": INDEX_SHA,
              "historical_sha256": history["sha256"], "future_manifest_sha256": future["sha256"],
              "sequence_screen_sha256": sequence["sha256"], "atom_screen_sha256": atom["sha256"],
              "full_index_rows": count, "chain_alias_keys": len(graph.parent),
              "candidate_representatives": len(candidates), "candidate_family_groups": len(rows),
              "chain_alias_blocked_groups": sum(r["blocked_by_chain_alias"] for r in rows),
              "direct_key_blocked_groups": sum(r["blocked_by_direct_key"] for r in rows),
              "unblocked_atom_viable_groups": len(survivors),
              "surviving_atom_viable_ids": sorted(id_ for r in survivors for id_ in r["atom_viable_ids"]),
              "candidate_rows": rows,
              "limitations": ["chain cluster/UniProt alias graph; unrelated pair partners are not joined",
                              "direct PDB/interface keys plus fixed observed-sequence homology screen",
                              "remote or structural homology can remain",
                              "no model scores or original validation/final residue labels used"]}
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    print("chain groups", len(rows), "alias blocked", result["chain_alias_blocked_groups"],
          "viable survivors", len(survivors), result["sha256"], flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    for name in ("index", "history", "future", "sequence", "atom", "output"):
        p.add_argument(name)
    a = p.parse_args()
    run(a.index, a.history, a.future, a.sequence, a.atom, a.output)
