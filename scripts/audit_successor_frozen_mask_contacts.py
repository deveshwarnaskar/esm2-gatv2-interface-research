"""Audit target C-alpha contacts at frozen binder design positions in V0 cache.

This is a descriptive audit after P0 caching, not a split selection or model fit.
It reads no validation/final-holdout material. The graph builder includes d <= 8 A.
"""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

EXPECTED_SHA256 = "d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17"
CUTOFF2 = 64.0


def edges_to_binder(binder, target):
    counts = [0] * len(binder)
    for i, a in enumerate(binder):
        for b in target:
            if sum((a[d] - b[d]) ** 2 for d in range(3)) <= CUTOFF2:
                counts[i] += 1
    return counts


def audit(path: Path):
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != EXPECTED_SHA256:
        raise ValueError(f"cache hash changed: {digest}")
    payload = json.loads(raw)
    if payload["status"] != "FROZEN_P0_AND_GEOMETRY_CACHE_NO_SUCCESSOR_TRAINING":
        raise ValueError("unexpected cache status")
    rows = []
    for r in payload["records"]:
        n = len(r["native_tokens"])
        if n == 0 or not (n == len(r["binder_design_ca"]) == len(r["base_log_probs"])):
            raise ValueError(f"design dimension mismatch in {r['example_id']}")
        if not (len(r["target_ca"]) == len(r["wrong_target_ca"]) == len(r["target_sequence"])):
            raise ValueError(f"target dimension mismatch in {r['example_id']}")
        for coords in (r["binder_design_ca"], r["target_ca"], r["wrong_target_ca"]):
            if any(len(v) != 3 or not all(math.isfinite(x) for x in v) for v in coords):
                raise ValueError(f"invalid coordinates in {r['example_id']}")
        plus = edges_to_binder(r["binder_design_ca"], r["target_ca"])
        minus = edges_to_binder(r["binder_design_ca"], r["wrong_target_ca"])
        rows.append({
            "example_id": r["example_id"], "family_id": r["family_id"],
            "split": r["split"], "n_design": n,
            "native_edges": sum(plus), "wrong_edges": sum(minus),
            "native_zero_edge_residues": plus.count(0),
            "wrong_zero_edge_residues": minus.count(0),
            "wrong_contact_residues": sum(v > 0 for v in minus),
        })
    summary = {}
    for split in ("train", "development"):
        rs = [r for r in rows if r["split"] == split]
        if not rs:
            raise ValueError(f"empty {split}")
        families = defaultdict(list)
        for row in rs:
            families[row["family_id"]].append(row)
        summary[split] = {
            "complexes": len(rs), "families": len(families),
            "residues": sum(r["n_design"] for r in rs),
            "native_edges": sum(r["native_edges"] for r in rs),
            "wrong_edges": sum(r["wrong_edges"] for r in rs),
            "wrong_zero_edge_residues": sum(r["wrong_zero_edge_residues"] for r in rs),
            "wrong_zero_edge_complexes": sum(r["wrong_edges"] == 0 for r in rs),
        }
    if len(rows) != 27 or summary["train"]["complexes"] != 20 or summary["development"]["complexes"] != 7:
        raise ValueError("frozen split membership changed")
    return {
        "schema_version": 1,
        "cache_sha256": digest,
        "cutoff_angstrom": 8.0,
        "graph_condition": "distance <= 8.0 Angstrom",
        "status": "POST_CACHE_GEOMETRY_AUDIT_NO_SUCCESSOR_TRAINING",
        "summary": summary,
        "per_complex": rows,
        "scope": payload["scope"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?",
                        default=Path("results/successor_pilot_cache_20261005/cache.json"))
    args = parser.parse_args()
    print(json.dumps(audit(args.cache), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
