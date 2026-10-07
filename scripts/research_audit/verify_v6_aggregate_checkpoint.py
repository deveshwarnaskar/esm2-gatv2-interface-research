"""Read-only aggregate audit; no model fitting, sequence design, or holdout access.

Usage: python verify_v6_aggregate_checkpoint.py ABDIST_JSON MANIFEST_JSON MPNN_JSON
Prints a JSON report. Inputs must be exact committed UTF-8 bytes.
"""
import hashlib
import json
import math
import statistics
import sys
from collections import Counter
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected):
    require(math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-10),
            f"Aggregate mismatch: {actual} versus {expected}")


def read(path):
    raw = Path(path).read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def main():
    require(len(sys.argv) == 4, "Pass AbDist, blind manifest, and MPNN evaluation JSON paths")
    a, ah = read(sys.argv[1])
    m, mh = read(sys.argv[2])
    p, ph = read(sys.argv[3])
    require(a["blind_manifest_sha256"] == mh, "Manifest digest mismatch")
    require(a["mpnn_evaluation_sha256"] == ph, "MPNN digest mismatch")
    for d in (a, p):
        require(d["original_validation_or_final_holdout_used"] is False,
                "Artifact reports protected split use")
    require(a["source_table_sha256"] == m["source_table_sha256"] == p["source_table_sha256"],
            "Source-table digests disagree")
    rows = a["rows"]
    require(len(rows) == len(m["rows"]) == a["rows_evaluated"] == p["rows_evaluated"] == 658,
            "Expected frozen 658 rows")
    ids = [r["source_index"] for r in rows]
    require(len(set(ids)) == 658 and set(ids) == set(range(658)), "Row indices changed")
    manifest = {r["source_index"]: r for r in m["rows"]}
    require(all(r["row_key"] == manifest[r["source_index"]]["row_key"]
                and r["pdb_name"] == manifest[r["source_index"]]["pdb_name"] for r in rows),
            "Manifest identity mismatch")
    panels = a["per_pdb"]
    require(len(panels) == a["pdbs_evaluated"] == 14, "Panel count changed")
    require(len({r["antigen_cluster"] for r in rows}) == a["antigen_sequence_clusters"] == 13,
            "Cluster count changed")
    counts = Counter(r["pdb_name"] for r in rows)
    require(all(counts[r["pdb_name"]] == r["n"] for r in panels), "Panel row counts differ")
    require(len(a["outer_hyperparameter_choices"]) == 13, "Fold count changed")
    fold_counts = Counter(r["antigen_cluster"] for r in rows)
    for f in a["outer_hyperparameter_choices"]:
        require(f["k"] in a["k_values"] and f["radius"] in a["radii"], "Choice outside grid")
        require(f["test_rows"] == fold_counts[f["outer_cluster"]]
                and f["test_rows"] + f["train_rows"] == 658, "Fold counts differ")
    for metric in ("spearman", "pearson"):
        close(statistics.mean(x[metric] for x in panels), a["aggregate"]["mean_" + metric])
    close(statistics.mean(x["direction"]["accuracy"] for x in panels),
          a["aggregate"]["mean_direction_accuracy"])
    mpnn = {r["pdb_name"]: r for r in p["per_pdb"]}
    for kind in ("binder", "complex"):
        deltas = []
        for x in panels:
            delta = x["spearman"] - mpnn[x["pdb_name"]][kind]["spearman"]
            close(delta, x["abdist_minus_" + kind + "_spearman"])
            deltas.append(delta)
        close(statistics.median(deltas), a["aggregate"]["median_abdist_minus_" + kind + "_spearman"])
    direction_rows = []
    for x in panels:
        positive_float = x["n"] * x["top_decile_beneficial"]["whole_beneficial_fraction"]
        positive = round(positive_float)
        close(positive_float, positive)
        nonneutral = x["direction"]["n_non_neutral"]
        require(0 <= positive <= nonneutral <= x["n"], "Invalid sign counts")
        always_negative = (nonneutral - positive) / nonneutral
        direction_rows.append({"panel": x["pdb_name"], "nonneutral": nonneutral,
                               "positive": positive, "always_negative_accuracy": always_negative,
                               "abdist_accuracy": x["direction"]["accuracy"]})
    print(json.dumps({
        "schema_version": 1,
        "scope": "artifact consistency and post-hoc aggregate sign diagnostic; not raw CV reproduction",
        "input_sha256": {"abdist": ah, "manifest": mh, "mpnn": ph},
        "artifact_checks_passed": True,
        "rows": 658, "panels": 14, "exact_antigen_clusters": 13,
        "protected_split_use_reported": False,
        "abdist_mean_spearman": a["aggregate"]["mean_spearman"],
        "posthoc_direction_diagnostic": {
            "changes_frozen_primary_result": False,
            "equal_panel_abdist_accuracy": statistics.mean(x["abdist_accuracy"] for x in direction_rows),
            "equal_panel_always_negative_accuracy": statistics.mean(x["always_negative_accuracy"] for x in direction_rows),
            "panels_with_same_accuracy": sum(math.isclose(x["abdist_accuracy"], x["always_negative_accuracy"], abs_tol=1e-12) for x in direction_rows),
            "panels": direction_rows,
            "caveat": "A constant sign comparator; equality of accuracies does not prove identical predictions."
        },
        "not_verified": ["raw predictions recomputed", "CV fitting rerun", "bootstrap intervals recomputed", "biological independence of exact-sequence clusters"]
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
