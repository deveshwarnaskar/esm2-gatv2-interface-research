"""Freeze a common V3-matched cohort from a train-derived manifest and audit."""
import argparse
import json
from pathlib import Path
from collections import Counter
from .data.dataset import canonical_json, read_manifest, write_manifest


def freeze(inner_manifest, pose_audit, output, audit_output):
    source = read_manifest(inner_manifest)
    evidence = json.loads(Path(pose_audit).read_text())
    if (evidence.get("variant") != "v3" or
            evidence.get("manifest_sha") != source["sha256"] or
            evidence.get("connectivity") != "8" or evidence.get("geometry") != "ca" or
            evidence.get("attempts") != 256):
        raise ValueError("V3 audit and source manifest/protocol mismatch")
    records = source["payload"]["records"]
    if len(evidence["rows"]) != len(records):
        raise ValueError("V3 audit is incomplete")
    by_id = {r["example_id"]: r for r in evidence["rows"]}
    if set(by_id) != {r["example_id"] for r in records}:
        raise ValueError("Audit IDs differ from train-derived manifest")
    matched = []
    excluded = []
    for r in records:
        a = by_id[r["example_id"]]
        if a["split"] != r["split"]:
            raise ValueError("Audit split disagrees")
        if a["matched"]:
            if not a["interface_receiver_mask_equal"] or not a["changed_receiver_features"]:
                raise ValueError("Invalid supposedly matched V3 row")
            matched.append(r)
        else:
            excluded.append(dict(example_id=r["example_id"], split=r["split"],
                                 reason=a["reason"]))
    counts = Counter(r["split"] for r in matched)
    families = {r["provenance"].get("diagnostic_component",
                 r["homology_groups"][0]) for r in matched if r["split"] == "val"}
    if counts["train"] < 200 or counts["val"] < 50 or len(families) < 25:
        raise ValueError(f"V3 common-cohort gate failed: {dict(counts)}, {len(families)} development components")
    metadata = dict(purpose="V3 matched exploratory common cohort",
                    parent_sha256=source["sha256"], pose_audit_variant="v3",
                    pose_attempts=256, counts=dict(counts),
                    development_component_count=len(families),
                    original_validation_and_final_holdout_excluded=True)
    sha = write_manifest(matched, output, metadata=metadata)
    summary = dict(manifest_sha=sha, parent_sha256=source["sha256"],
                   counts=dict(counts), development_component_count=len(families),
                   excluded=excluded,
                   matched_ids=sorted(r["example_id"] for r in matched))
    with Path(audit_output).open("x") as stream:
        stream.write(canonical_json(summary)+"\n")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--pose-audit", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--audit-output", required=True)
    a = p.parse_args()
    result = freeze(a.manifest, a.pose_audit, a.output, a.audit_output)
    print(canonical_json({k: result[k] for k in
                          ("manifest_sha", "counts", "development_component_count")}))


if __name__ == "__main__":
    main()
