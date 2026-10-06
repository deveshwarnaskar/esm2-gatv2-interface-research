"""Descriptive, score-blind contact balance audit for frozen V0 pose pairs.

Only frozen train/development geometry is read. This never selects examples for
training or a benchmark and cannot establish all-atom physical plausibility.
"""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

CACHE_SHA256 = "d08c3581d77b43112a81336027aeb6acc17f868e2342394a88f54a798525ff17"


def contact_set(point, target, cutoff2=64.0):
    return {j for j, q in enumerate(target)
            if sum((point[k] - q[k]) ** 2 for k in range(3)) <= cutoff2}


def analyze(cache):
    raw = cache.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    if sha != CACHE_SHA256:
        raise ValueError(f"unexpected frozen cache SHA256: {sha}")
    data = json.loads(raw)
    if data["status"] != "FROZEN_P0_AND_GEOMETRY_CACHE_NO_SUCCESSOR_TRAINING":
        raise ValueError("unexpected cache status")
    rows = []
    for rec in data["records"]:
        n = len(rec["binder_design_ca"])
        if n != len(rec["design_positions_zero_based"]) or n != len(rec["native_tokens"]):
            raise ValueError("design position mapping mismatch")
        if len(rec["target_ca"]) != len(rec["wrong_target_ca"]) != len(rec["target_sequence"]):
            raise ValueError("target mapping mismatch")
        for coords in (rec["binder_design_ca"], rec["target_ca"], rec["wrong_target_ca"]):
            if any(len(p) != 3 or not all(math.isfinite(v) for v in p) for p in coords):
                raise ValueError("invalid coordinate")
        plus = [contact_set(p, rec["target_ca"]) for p in rec["binder_design_ca"]]
        minus = [contact_set(p, rec["wrong_target_ca"]) for p in rec["binder_design_ca"]]
        both = [i for i in range(n) if plus[i] and minus[i]]
        ratio = [i for i in both if 0.5 <= len(minus[i]) / len(plus[i]) <= 2]
        different = [i for i in both if plus[i] != minus[i]]
        balanced_different = [i for i in ratio if plus[i] != minus[i]]
        # The original target residue indices are invariant under rigid docking;
        # overlap quantifies whether the control presents a different contact map.
        rows.append({
            "example_id": rec["example_id"], "family_id": rec["family_id"],
            "split": rec["split"], "n_design": n,
            "native_contact_positions": sum(bool(p) for p in plus),
            "wrong_contact_positions": sum(bool(p) for p in minus),
            "both_contact_positions": len(both),
            "balanced_0p5_to_2x_positions": len(ratio),
            "different_contact_map_positions": len(different),
            "balanced_different_contact_map_positions": len(balanced_different),
            "all_positions_contact_retained": len(both) == n,
            "all_positions_balanced_and_different": len(balanced_different) == n,
            "native_edges": sum(map(len, plus)), "wrong_edges": sum(map(len, minus)),
            "balanced_position_indices_zero_based": [rec["design_positions_zero_based"][i] for i in ratio],
        })
    summary = {}
    for split in ("train", "development"):
        rs = [r for r in rows if r["split"] == split]
        if not rs:
            raise ValueError("empty split")
        fields = ("n_design", "native_contact_positions", "wrong_contact_positions",
                  "both_contact_positions", "balanced_0p5_to_2x_positions",
                  "different_contact_map_positions", "balanced_different_contact_map_positions",
                  "native_edges", "wrong_edges")
        summary[split] = {"complexes": len(rs), "families": len({r["family_id"] for r in rs}),
                          **{k: sum(r[k] for r in rs) for k in fields},
                          "all_positions_contact_retained_complexes": sum(r["all_positions_contact_retained"] for r in rs),
                          "all_positions_balanced_and_different_complexes": sum(r["all_positions_balanced_and_different"] for r in rs)}
    if len(rows) != 27 or summary["train"]["complexes"] != 20 or summary["development"]["complexes"] != 7:
        raise ValueError("frozen V0 membership changed")
    return {"schema_version": 1, "status": "DESCRIPTIVE_POST_HOC_GEOMETRY_AUDIT_NO_MODEL_SELECTION",
            "cache_sha256": sha, "ca_cutoff_angstrom": 8.0,
            "balance_definition": "both poses contact at a frozen position and wrong/native CA edge count ratio is within [0.5, 2]",
            "interpretation_limit": "No all-atom clash gate or independent family confirmation; counts do not license training subset selection.",
            "summary": summary, "per_complex": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, nargs="?", default=Path("results/successor_pilot_cache_20261005/cache.json"))
    args = parser.parse_args()
    print(json.dumps(analyze(args.cache), sort_keys=True, indent=2))
