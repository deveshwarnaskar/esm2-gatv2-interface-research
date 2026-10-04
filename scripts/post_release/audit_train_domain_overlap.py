"""Conservative domain-overlap sensitivity on fixed Train family representatives.

Only pre-existing historical and future chain sequences are exclusion anchors.
All representatives are examined without inspecting any model output.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical_json(value).encode()).hexdigest()


def overlap(a, b, aligner):
    if a == b:
        return {"identity": 1., "aligned": len(a), "shorter_coverage": 1., "longer_coverage": 1.}
    if min(len(a), len(b)) / max(len(a), len(b)) < .4:
        return None
    aln = next(iter(aligner.align(a, b)), None)
    if aln is None:
        return None
    n = matches = 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        n += a1 - a0
        matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    if n < 40 or n / min(len(a), len(b)) < .8 or n / max(len(a), len(b)) < .4:
        return None
    identity = matches / n
    if identity < .3:
        return None
    return {"identity": float(identity), "aligned": int(n),
            "shorter_coverage": float(n / min(len(a), len(b))),
            "longer_coverage": float(n / max(len(a), len(b)))}


def run(screen_path, history_path, future_path, output):
    screen = json.loads(Path(screen_path).read_text())
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    assert screen["sha256"] == "5fef87a65917626a4ef14d4f5c5d12279b1271c5c59899cbe3512a89399996a4"
    assert history["sha256"] == screen["historical_sha256"]
    assert future["sha256"] == screen["future_manifest_sha256"]
    anchors = {}
    for r in history["records"]:
        for s in r["sequences"]:
            anchors.setdefault(s, []).append("history:" + r.get("id", r["pdb_id"]))
    for r in future["payload"]["records"]:
        for k in ("target", "binder"):
            anchors.setdefault(r[k]["sequence"], []).append("future:" + r["example_id"])
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-.5)
    rows = []
    for e in screen["representatives"]:
        hits = []
        for role, query in zip(("R", "L"), e["sequences"]):
            for subject, names in sorted(anchors.items()):
                hit = overlap(query, subject, aligner)
                if hit:
                    hits.append({"role": role, "anchor_ids": names, **hit})
        rows.append({"id": e["official_row"]["id"], "domain_overlap": bool(hits),
                     "hits": hits})
    result = {"schema": 1, "score_blind": True, "sequence_screen_sha256": screen["sha256"],
              "params": {"identity": .3, "min_aligned": 40, "shorter_coverage": .8,
                         "longer_coverage": .4, "matrix": "BLOSUM62", "gap_open": -10,
                         "gap_extension": -.5},
              "counts": dict(Counter("overlap" if x["domain_overlap"] else "no_overlap" for x in rows)),
              "rows": rows,
              "limitations": ["sequence domain heuristic cannot exclude all remote or structural homologs",
                              "only the fixed first-120 candidate family representatives are screened"]}
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    print(result["counts"], result["sha256"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for name in ("screen", "history", "future", "output"):
        p.add_argument(name)
    a = p.parse_args()
    run(a.screen, a.history, a.future, a.output)
