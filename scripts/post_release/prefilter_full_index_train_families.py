"""Score-blind broad Train source selection after full-index chain-alias exclusion.

Uses the pinned full index and metadata. It joins only a chain's own cluster
and UniProt, then greedily chooses hash-ranked pairs with disjoint family roots.
Observed sequence, deposited atoms and remote homology remain later gates.
"""
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq

from interface_esm.data.cohort import COLUMNS, INDEX_SHA, METADATA_SHA, row_keys
from interface_esm.data.dataset import canonical_json, digest
from audit_train_chain_family_aliases import Union, partner, direct


LIMIT = 400
PREVIOUS_INVENTORY_SHA = "9e65acc102372e132156d76757af3178a129ebc3f393fe890a39d8eb70862968"
FULL400_ALIAS_SHA = "fe212a9d4d7e1cbde8409a475db3189de692a33e192288b66b2767628acab2bb"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def run(index_path, metadata_path, history_path, future_path, old_inventory_path,
        full400_alias_path, output, diagnostic_output=None):
    assert sha(index_path) == INDEX_SHA and sha(metadata_path) == METADATA_SHA
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    old_inventory = json.loads(Path(old_inventory_path).read_text())
    alias = json.loads(Path(full400_alias_path).read_text())
    assert old_inventory["sha256"] == PREVIOUS_INVENTORY_SHA
    assert alias["sha256"] == FULL400_ALIAS_SHA
    assert history["sha256"] == old_inventory["historical_sha256"] == alias["historical_sha256"]
    assert future["sha256"] == old_inventory["future_manifest_sha256"] == alias["future_manifest_sha256"]
    assert len(history["records"]) == 508 and len(future["payload"]["records"]) == 18
    length_table = pq.read_table(metadata_path, columns=["id", "length_resolved_1", "length_resolved_2"])
    a, b = length_table["length_resolved_1"], length_table["length_resolved_2"]
    valid = pc.and_(pc.and_(pc.greater_equal(a, 30), pc.less_equal(a, 256)),
                    pc.and_(pc.greater_equal(b, 30), pc.less_equal(b, 256)))
    valid = pc.and_(valid, pc.less_equal(pc.add(a, b), 384))
    eligible = set(length_table.filter(valid)["id"].to_pylist())
    old_keys = set().union(*(row_keys(r["official_row"]) for r in history["records"]))
    old_pdbs = {r["pdb_id"].lower() for r in history["records"]}
    old_pdbs.update(r["pdb_id"].lower() for r in future["payload"]["records"])
    old_uniprot = {r["official_row"][key] for r in history["records"]
                   for key in ("uniprot_R", "uniprot_L") if r["official_row"].get(key)}
    graph = Union()
    candidates = []
    counts = Counter()
    for batch in pq.ParquetFile(index_path).iter_batches(batch_size=8192, columns=COLUMNS):
        for row in batch.to_pylist():
            for role in ("R", "L"):
                graph.connect(partner(row, role))
            counts["full_index"] += 1
            if row["split"] != "train":
                continue
            counts["all_train"] += 1
            if row["id"] not in eligible:
                continue
            counts["length_eligible"] += 1
            keys = row_keys(row)
            if not any(k == "pdb" for k, _ in keys) or not any(k == "interface" for k, _ in keys):
                continue
            if keys & old_keys or row["pdb_id"].lower() in old_pdbs:
                continue
            if row["uniprot_R"] == row["uniprot_L"]:
                continue
            counts["official_disjoint"] += 1
            if row["uniprot_R"] in old_uniprot or row["uniprot_L"] in old_uniprot:
                continue
            counts["uniprot_disjoint"] += 1
            candidates.append(row)
        if counts["full_index"] % 200000 < len(batch):
            print("full-index rows", counts["full_index"], flush=True)
    assert counts["full_index"] == alias["full_index_rows"]
    assert {k: counts[k] for k in old_inventory["counts"]} == old_inventory["counts"]
    ranked = sorted(candidates, key=lambda r: (digest(["unused-pinder-train-v1", r["id"]]), r["id"]))
    assert ranked[:400] == old_inventory["candidate_rows"]
    # Resolve anchors only after every full-index union has been made.
    old_direct = set()
    old_roots = set()
    for entry in history["records"]:
        row = entry["official_row"]
        old_direct.update(direct(row))
        for role in ("R", "L"):
            keys = partner(row, role)
            graph.connect(keys)
            old_roots.update(graph.find(key) for key in keys)
    for entry in future["payload"]["records"]:
        old_direct.add(("pdb", entry["pdb_id"].lower()))
    old_roots = {graph.find(key) for key in old_roots}
    selected = []
    occupied = set()
    rejections = Counter()
    same_root_detail = Counter()
    same_root_component_size = Counter()
    for row in ranked:
        roots = []
        for role in ("R", "L"):
            keys = partner(row, role)
            if not keys:
                roots = []
                break
            resolved = {graph.find(key) for key in keys}
            if len(resolved) != 1:
                raise ValueError("same-chain aliases disconnected in full graph")
            roots.append(next(iter(resolved)))
        if len(roots) != 2:
            rejections["missing_chain_alias"] += 1
        elif roots[0] == roots[1]:
            rejections["same_family_partners"] += 1
            if row["cluster_id_R"] == row["cluster_id_L"]:
                same_root_detail["direct_same_chain_cluster"] += 1
            else:
                same_root_detail["distinct_chain_clusters_connected_transitively"] += 1
            if row["uniprot_R"] == row["uniprot_L"]:
                same_root_detail["direct_same_uniprot"] += 1
            same_root_component_size[str(roots[0])] += 1
        elif any(root in old_roots for root in roots) or direct(row) & old_direct:
            rejections["historical_or_future_alias"] += 1
        elif any(root in occupied for root in roots):
            rejections["already_selected_family"] += 1
        else:
            selected.append(row)
            occupied.update(roots)
            if len(selected) == LIMIT:
                break
    result = {"schema": 1, "score_blind": True, "index_sha256": INDEX_SHA,
              "metadata_sha256": METADATA_SHA, "historical_sha256": history["sha256"],
              "future_manifest_sha256": future["sha256"],
              "old_inventory_sha256": PREVIOUS_INVENTORY_SHA, "full400_alias_sha256": FULL400_ALIAS_SHA,
              "counts": dict(counts), "ranked_metadata_candidates": len(ranked),
              "selected_rows": len(selected), "selection_rejections": dict(rejections),
              "selection": "first 400 disjoint chain-family pairs by original fixed SHA256 ID rank after full-index alias exclusion",
              "candidate_rows": selected,
              "limitations": ["official cluster/UniProt graph can conflate different remote families",
                              "observed sequence and deposition-quality checks remain pending",
                              "remote or structural homology remains possible",
                              "no model scores or original validation/final residue labels used"]}
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    if diagnostic_output is not None:
        diagnostic = {"schema": 1, "score_blind": True,
                      "prefilter_sha256": result["sha256"],
                      "same_root_pairs": rejections["same_family_partners"],
                      "same_root_detail": dict(same_root_detail),
                      "top_same_root_components": same_root_component_size.most_common(10),
                      "limitations": ["direct chain-cluster equality versus transitive alias closure only",
                                      "these categories are not biological homology classifications"]}
        diagnostic["sha256"] = digest(diagnostic)
        Path(diagnostic_output).write_text(canonical_json(diagnostic) + "\n")
        print("alias diagnostic", diagnostic["same_root_detail"], diagnostic["sha256"], flush=True)
    print("selected", len(selected), "rejections", dict(rejections), result["sha256"], flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    for key in ("index", "metadata", "history", "future", "old_inventory", "full400_alias", "output"):
        p.add_argument(key)
    p.add_argument("--diagnostic-output")
    x = p.parse_args()
    run(x.index, x.metadata, x.history, x.future, x.old_inventory, x.full400_alias,
        x.output, x.diagnostic_output)
