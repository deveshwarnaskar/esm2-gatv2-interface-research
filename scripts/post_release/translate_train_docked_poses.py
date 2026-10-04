"""Exploratory score-blind bounded translation of archived Train all-atom poses.

This extension leaves the original LightDock 0/30 audit intact. Each generated
pose is rigidly aligned by its target, then translated on the locked V6 grid;
the existing heavy-atom and C-alpha gates are applied without model scores.
"""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from audit_train_lightdock import align, parsed
from relax_v6_pose_control import eligible_ca, offsets


ARCHIVE_SHA = "b9ad77552e2fd3b2690b8fc6139adb05f7115d0c1491c81815cac6b46537c23b"
AUDIT_SHA = "49a1b50b2b6af80064a9b11e2d448f2405cc82cab779d67588321690b7fe59f2"


def run(archive_path, audit_path, output):
    raw = Path(archive_path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ARCHIVE_SHA
    audit_raw = Path(audit_path).read_bytes()
    assert hashlib.sha256(audit_raw).hexdigest() == AUDIT_SHA
    audit = json.loads(audit_raw)
    assert audit["candidate_count"] == 30 and audit["qualified_count"] == 0
    assert all(row["reason"] == "heavy clash" for row in audit["rows"])
    with tempfile.TemporaryDirectory() as temporary:
        with ZipFile(archive_path) as z:
            assert all((p.startswith("experimental_lightdock_pilot/") or
                        p == "experimental_lightdock_audit.json") and ".." not in Path(p).parts
                       for p in z.namelist())
            z.extractall(temporary)
        root = Path(temporary) / "experimental_lightdock_pilot"
        record = json.loads((root / "source_record.json").read_text())
        assert record["split"] == "train" and record["example_id"] == audit["train_example_id"]
        target = next(c for c in parsed(root / "target.pdb") if c[1] == record["target"]["sequence"])
        binder = next(c for c in parsed(root / "binder.pdb") if c[1] == record["binder"]["sequence"])
        ta = np.asarray(record["target"]["backbone"], dtype=float)[:, 1, :]
        ba = np.asarray(record["binder"]["backbone"], dtype=float)[:, 1, :]
        tm = np.asarray(record["target"]["atom_mask"], dtype=bool)[:, 1]
        bm = np.asarray(record["binder"]["atom_mask"], dtype=bool)[:, 1]
        assert np.allclose(target[2], ta, atol=.005) and np.allclose(binder[2], ba, atol=.005)
        t, b = ta[tm], ba[bm]
        native = cdist(t, b) <= 8
        binder_site = native.any(axis=0)
        target_patch = t[native.any(axis=1)].mean(axis=0)
        tree = cKDTree(target[3])
        native_contacts = sum(map(len, tree.query_ball_point(binder[3], r=5)))
        assert native_contacts == 356
        rows = []
        for original in audit["rows"]:
            path = root / "swarm_0" / original["file"]
            assert hashlib.sha256(path.read_bytes()).hexdigest() == original["sha256"]
            chains = parsed(path)
            matches_t = [c for c in chains if c[1] == record["target"]["sequence"]]
            matches_b = [c for c in chains if c[1] == record["binder"]["sequence"]]
            assert len(matches_t) == len(matches_b) == 1
            pt, pb = matches_t[0], matches_b[0]
            assert all(q[4]["backbone_complete_fraction"] >= .95 and
                       q[4]["median_heavy_atoms_per_residue"] >= 4 for q in (pt, pb))
            rot, trans, rms = align(pt[2], ta)
            assert rms <= .5 and abs(rms - original["target_alignment_rmsd"]) < 1e-4
            heavy = pb[3] @ rot + trans
            ca = pb[2] @ rot + trans
            assert abs(float(tree.query(heavy, k=1)[0].min()) - original["min_heavy_distance"]) < 1e-5
            normal = ca[bm][binder_site].mean(axis=0) - target_patch
            assert np.linalg.norm(normal) > 1e-8
            normal /= np.linalg.norm(normal)
            row = {"file": path.name, "sha256": original["sha256"], "original_qualified": False,
                   "translated_qualified": False, "grid_checks": 0, "clash_free_checks": 0,
                   "heavy_balanced_checks": 0, "clash_free_ratio_below": 0,
                   "clash_free_ratio_above": 0, "clash_free_ratio_min": None,
                   "clash_free_ratio_max": None}
            for shift, radial, tangent_a, tangent_b in offsets(normal):
                row["grid_checks"] += 1
                moved_heavy = heavy + shift
                minimum = float(tree.query(moved_heavy, k=1)[0].min())
                if minimum < 2.2:
                    continue
                row["clash_free_checks"] += 1
                contacts = sum(map(len, tree.query_ball_point(moved_heavy, r=5)))
                ratio = contacts / native_contacts
                row["clash_free_ratio_min"] = (ratio if row["clash_free_ratio_min"] is None
                                               else min(ratio, row["clash_free_ratio_min"]))
                row["clash_free_ratio_max"] = (ratio if row["clash_free_ratio_max"] is None
                                               else max(ratio, row["clash_free_ratio_max"]))
                if ratio < .7:
                    row["clash_free_ratio_below"] += 1
                elif ratio > 1.3:
                    row["clash_free_ratio_above"] += 1
                if not .7 <= ratio <= 1.3:
                    continue
                row["heavy_balanced_checks"] += 1
                metrics = eligible_ca(t, b, ca[bm] + shift, native,
                                      audit["masked_binder_ca_indices"])
                if metrics is None:
                    continue
                row.update(translated_qualified=True,
                           shift={"radial": radial, "tangent_a": tangent_a,
                                  "tangent_b": tangent_b, "vector": shift.tolist()},
                           min_heavy_distance=minimum, decoy_heavy_contacts_5a=contacts,
                           heavy_contact_ratio=ratio, **metrics)
                break
            rows.append(row)
    result = {"schema": 1, "exploratory": True, "score_blind": True,
              "train_example_id": audit["train_example_id"], "archive_sha256": ARCHIVE_SHA,
              "original_audit_sha256": AUDIT_SHA, "original_qualified_count": 0,
              "candidate_count": len(rows),
              "translated_qualified_count": sum(r["translated_qualified"] for r in rows),
              "grid_checks": sum(r["grid_checks"] for r in rows),
              "clash_free_checks": sum(r["clash_free_checks"] for r in rows),
              "heavy_balanced_checks": sum(r["heavy_balanced_checks"] for r in rows),
              "clash_free_ratio_below": sum(r["clash_free_ratio_below"] for r in rows),
              "clash_free_ratio_above": sum(r["clash_free_ratio_above"] for r in rows),
              "rows": rows,
              "limitations": ["one Train family; cannot establish independent coverage",
                              "post hoc geometric rescue, distinct from original LightDock success",
                              "no model scores or native versus wrong-pose NLL"]}
    body = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False)
    result["sha256"] = hashlib.sha256(body.encode()).hexdigest()
    Path(output).write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print({k: result[k] for k in ("candidate_count", "translated_qualified_count",
                                     "grid_checks", "clash_free_checks", "heavy_balanced_checks", "sha256")},
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive")
    parser.add_argument("original_audit")
    parser.add_argument("output")
    args = parser.parse_args()
    run(args.archive, args.original_audit, args.output)
