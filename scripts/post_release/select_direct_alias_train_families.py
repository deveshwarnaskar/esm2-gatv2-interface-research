"""Score-blind direct-alias Train sensitivity selection without giant transitivity.

Direct same-chain PINDER cluster and UniProt keys exclude historical overlap
and enforce pairwise selected disjointness. Observed/structural homology remain
separate gates. This does not supersede the conservative graph prefilter.
"""
from collections import Counter
import hashlib
import json
from pathlib import Path

import pyarrow.compute as pc
import pyarrow.parquet as pq

from interface_esm.data.cohort import COLUMNS, INDEX_SHA, METADATA_SHA, row_keys
from interface_esm.data.dataset import canonical_json, digest
from audit_train_chain_family_aliases import partner, direct


OLD_SHA = "9e65acc102372e132156d76757af3178a129ebc3f393fe890a39d8eb70862968"
GRAPH_SHA = "a6eb9cc96da488e002eb3497df20be62d43399370da78017843463516632e760"


def file_sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while chunk := stream.read(1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def run(index, metadata, history_path, future_path, old_path, graph_path, output):
    assert file_sha(index) == INDEX_SHA and file_sha(metadata) == METADATA_SHA
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    old = json.loads(Path(old_path).read_text())
    graph = json.loads(Path(graph_path).read_text())
    assert old["sha256"] == OLD_SHA and graph["sha256"] == GRAPH_SHA
    assert history["sha256"] == old["historical_sha256"] == graph["historical_sha256"]
    assert future["sha256"] == old["future_manifest_sha256"] == graph["future_manifest_sha256"]
    lengths = pq.read_table(metadata, columns=["id", "length_resolved_1", "length_resolved_2"])
    a, b = lengths["length_resolved_1"], lengths["length_resolved_2"]
    valid = pc.and_(pc.and_(pc.greater_equal(a, 30), pc.less_equal(a, 256)),
                    pc.and_(pc.greater_equal(b, 30), pc.less_equal(b, 256)))
    valid = pc.and_(valid, pc.less_equal(pc.add(a, b), 384))
    eligible = set(lengths.filter(valid)["id"].to_pylist())
    old_keys = set().union(*(row_keys(x["official_row"]) for x in history["records"]))
    old_pdb = {x["pdb_id"].lower() for x in history["records"]}
    old_pdb.update(x["pdb_id"].lower() for x in future["payload"]["records"])
    old_uniprot = {x["official_row"][key] for x in history["records"]
                   for key in ("uniprot_R", "uniprot_L") if x["official_row"].get(key)}
    old_direct = set().union(*(direct(x["official_row"]) for x in history["records"]))
    old_direct.update(("pdb", x["pdb_id"].lower()) for x in future["payload"]["records"])
    old_partners = {key for x in history["records"] for role in ("R", "L")
                    for key in partner(x["official_row"], role)}
    candidates = []
    counts = Counter()
    for batch in pq.ParquetFile(index).iter_batches(batch_size=8192, columns=COLUMNS):
        for row in batch.to_pylist():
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
            if keys & old_keys or row["pdb_id"].lower() in old_pdb:
                continue
            if row["uniprot_R"] == row["uniprot_L"]:
                continue
            counts["official_disjoint"] += 1
            if row["uniprot_R"] in old_uniprot or row["uniprot_L"] in old_uniprot:
                continue
            counts["uniprot_disjoint"] += 1
            candidates.append(row)
    assert counts["full_index"] == graph["counts"]["full_index"]
    assert {k: counts[k] for k in old["counts"]} == old["counts"]
    ranked = sorted(candidates, key=lambda r: (digest(["unused-pinder-train-v1", r["id"]]), r["id"]))
    assert ranked[:400] == old["candidate_rows"]
    selected = []
    seen_partner = set()
    seen_direct = set()
    rejected = Counter()
    for row in ranked:
        rp, lp = set(partner(row, "R")), set(partner(row, "L"))
        direct_keys = direct(row)
        if not rp or not lp:
            rejected["missing_chain_alias"] += 1
        elif rp & lp:
            rejected["direct_same_chain_alias"] += 1
        elif rp & old_partners or lp & old_partners or direct_keys & old_direct:
            rejected["direct_historical_or_future_alias"] += 1
        elif (rp | lp) & seen_partner or direct_keys & seen_direct:
            rejected["direct_alias_to_selected"] += 1
        else:
            selected.append(row)
            seen_partner.update(rp | lp)
            seen_direct.update(direct_keys)
            if len(selected) == 400:
                break
    result = {"schema": 1, "score_blind": True, "sensitivity": True,
              "index_sha256": INDEX_SHA, "metadata_sha256": METADATA_SHA,
              "historical_sha256": history["sha256"], "future_manifest_sha256": future["sha256"],
              "old_inventory_sha256": OLD_SHA, "graph_prefilter_sha256": GRAPH_SHA,
              "counts": dict(counts), "ranked_metadata_candidates": len(ranked),
              "selected_rows": len(selected), "selection_rejections": dict(rejected),
              "selection": "first 400 fixed-hash-ranked Train pairs disjoint by direct chain cluster/UniProt and PDB/interface keys",
              "candidate_rows": selected,
              "limitations": ["direct aliases omit transitive full-index links; graph prefilter retained separately",
                              "observed sequence/domain, deposited atoms and remote/structural homology pending",
                              "no model scores or original validation/final residue labels used"]}
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    print("direct selected", len(selected), dict(rejected), result["sha256"], flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    for x in ("index", "metadata", "history", "future", "old", "graph", "output"):
        p.add_argument(x)
    a = p.parse_args()
    run(a.index, a.metadata, a.history, a.future, a.old, a.graph, a.output)
