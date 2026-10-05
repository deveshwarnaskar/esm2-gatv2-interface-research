"""Audit native versus rigid-body wrong-pose matchability before model fits."""
import argparse
from collections import Counter
from pathlib import Path
from .data.dataset import canonical_json, read_manifest, record_to_pair
from .pose_control import matched_wrong_pose
from .pose_control_v2 import matched_wrong_pose_v2
from .pose_control_v3 import matched_wrong_pose_v3
from .pose_control_v4 import matched_wrong_pose_v4


def audit(manifest, *, connectivity="8", geometry="ca", attempts=128, variant="v1"):
    if variant not in {"v1", "v2", "v3", "v4"}:
        raise ValueError("Unknown control variant")
    generator = {"v1": matched_wrong_pose, "v2": matched_wrong_pose_v2,
                 "v3": matched_wrong_pose_v3,
                 "v4": matched_wrong_pose_v4}[variant]
    document = read_manifest(manifest)
    rows = []
    for record in document["payload"]["records"]:
        if record["split"] not in {"train", "val"}:
            raise ValueError("Inner manifest contains a forbidden split")
        pair = record_to_pair(record)
        try:
            match = generator(pair, connectivity, geometry, attempts=attempts)
            rows.append(dict(split=record["split"], matched=True, **match.audit))
        except ValueError as exc:
            rows.append(dict(split=record["split"], example_id=pair.example_id,
                             matched=False, reason=str(exc)))
    counts = Counter((r["split"], r["matched"]) for r in rows)
    return dict(manifest_sha=document["sha256"], variant=variant, connectivity=connectivity,
                geometry=geometry, attempts=attempts,
                counts={f"{split}_{'matched' if matched else 'failed'}": count
                        for (split, matched), count in sorted(counts.items())},
                rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--connectivity", default="8")
    parser.add_argument("--geometry", default="ca", choices=["ca", "frames"])
    parser.add_argument("--attempts", type=int, default=128)
    parser.add_argument("--variant", choices=["v1", "v2", "v3", "v4"], default="v1")
    args = parser.parse_args()
    report = audit(args.manifest, connectivity=args.connectivity,
                   geometry=args.geometry, attempts=args.attempts, variant=args.variant)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x") as stream:
        stream.write(canonical_json(report) + "\n")
    print(canonical_json({k: report[k] for k in ("manifest_sha", "variant", "counts",
                                                 "connectivity", "geometry", "attempts")}))


if __name__ == "__main__":
    main()
