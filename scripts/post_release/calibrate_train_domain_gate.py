"""Composition-preserving null calibration of the permissive domain overlap gate."""
import argparse
import hashlib
import json
from pathlib import Path
import random

from Bio.Align import PairwiseAligner, substitution_matrices
from audit_train_domain_overlap import canonical_json, digest, overlap


def run(screen_path, history_path, future_path, output):
    screen = json.loads(Path(screen_path).read_text())
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    assert screen["sha256"] == "5fef87a65917626a4ef14d4f5c5d12279b1271c5c59899cbe3512a89399996a4"
    anchors = sorted({s for r in history["records"] for s in r["sequences"]} |
                     {r[k]["sequence"] for r in future["payload"]["records"] for k in ("target", "binder")})
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-.5)
    rows = []
    for i, e in enumerate(screen["representatives"]):
        trials = []
        for replicate in range(2):
            hits = 0
            for role, seq in zip(("R", "L"), e["sequences"]):
                seed = int(hashlib.sha256(canonical_json(["domain-null-v1", e["official_row"]["id"], role, replicate]).encode()).hexdigest()[:16], 16)
                shuffled = list(seq)
                random.Random(seed).shuffle(shuffled)
                query = "".join(shuffled)
                hits += sum(overlap(query, anchor, aligner) is not None for anchor in anchors)
            trials.append(hits)
        rows.append({"id": e["official_row"]["id"], "shuffled_hit_counts": trials})
        if i % 5 == 0:
            print("calibration", i, "/", len(screen["representatives"]), flush=True)
    result = {"schema": 1, "screen_sha256": screen["sha256"], "null": "deterministic whole-chain composition-preserving shuffles, two per representative",
              "representative_count": len(rows), "shuffled_representative_trials": 2 * len(rows),
              "shuffled_trials_flagged": sum(n > 0 for row in rows for n in row["shuffled_hit_counts"]),
              "rows": rows}
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    print(result["shuffled_trials_flagged"], "/", result["shuffled_representative_trials"], result["sha256"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("screen", "history", "future", "output"):
        p.add_argument(name)
    a = p.parse_args()
    run(a.screen, a.history, a.future, a.output)
