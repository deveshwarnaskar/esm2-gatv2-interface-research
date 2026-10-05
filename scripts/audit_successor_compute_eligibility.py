"""Score-blind compute-eligibility audit for the frozen successor split.

No ProteinMPNN model is constructed. The audit reconstructs the already-frozen
Dockground pairs and verifies source identity, wrong-pose identity, design masks,
and backbone atom completeness required by the frozen full-backbone P0 base.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import runpy

import torch

EXPECTED_SPLIT_SHA256 = "af04715f1407416627a9bb4f6a19816aeb99ff4df1f642d953d430fed97019a8"
EXPECTED_QUEUE_SHA256 = "53e0cd74f90cedae86350b1104bc233ef188fb26222600b39407f46b1301247b"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def expected_members(split_manifest: dict) -> list[dict]:
    rows = []
    for component in split_manifest["components"]:
        for member in component["members"]:
            rows.append({
                "family_id": component["family_id"],
                "split": component["split"],
                **member,
            })
    return sorted(rows, key=lambda x: (x["split"], x["family_id"], x["pdb_id"]))


def validate_prepared(item, expected: dict) -> dict:
    """Validate reconstructed data without invoking any model."""
    physical = expected["physical"]
    manifest = item.manifest_row
    pdb = expected["pdb_id"]
    failures = []

    if manifest["bound_pdb"] != pdb:
        failures.append("pdb_id_mismatch")
    if manifest["selection_sha256"] != expected["selection_sha256"]:
        failures.append("selection_sha256_mismatch")
    for field in ("nested_tar_sha256", "receptor_pdb_sha256", "decoy_pdb_sha256"):
        if manifest[field] != physical[field]:
            failures.append(f"{field}_mismatch")
    if manifest["design_positions_zero_based"] != physical["design_positions_zero_based"]:
        failures.append("design_positions_mismatch")
    if manifest["wrong_pose"]["model_index_1based"] != physical["wrong_pose"]["model_index_1based"]:
        failures.append("wrong_pose_index_mismatch")

    design = torch.tensor(physical["design_positions_zero_based"], dtype=torch.long)
    if design.numel() < 1:
        failures.append("empty_design_mask")
        design_complete = False
    elif design.min() < 0 or design.max() >= len(item.pair.binder.sequence):
        failures.append("design_index_out_of_range")
        design_complete = False
    else:
        design_complete = bool(item.pair.binder.atom4_mask[design].all().item())
        if not design_complete:
            failures.append("binder_design_position_missing_ncco")

    target_ca_complete = bool(item.pair.target.atom_mask[:, 1].all().item())
    wrong_target_ca_complete = bool(item.wrong_pair.target.atom_mask[:, 1].all().item())
    if not target_ca_complete:
        failures.append("target_missing_ca")
    if not wrong_target_ca_complete:
        failures.append("wrong_target_missing_ca")

    return {
        "pdb_id": pdb,
        "example_id": expected["example_id"],
        "family_id": expected["family_id"],
        "split": expected["split"],
        "design_position_count": len(physical["design_positions_zero_based"]),
        "binder_design_ncco_complete": design_complete,
        "target_ca_complete": target_ca_complete,
        "wrong_target_ca_complete": wrong_target_ca_complete,
        "wrong_pose_model_index_1based": physical["wrong_pose"]["model_index_1based"],
        "eligible": not failures,
        "failures": failures,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--split-manifest", type=Path, required=True)
    ap.add_argument("--queue", type=Path, required=True)
    ap.add_argument("--nested-tar-dir", type=Path, required=True)
    ap.add_argument("--curation-script", type=Path,
                    default=Path("scripts/run_dockground_proteinmpnn_pilot.py"))
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    if sha256_file(args.split_manifest) != EXPECTED_SPLIT_SHA256:
        raise ValueError("frozen split manifest SHA256 changed")
    if sha256_file(args.queue) != EXPECTED_QUEUE_SHA256:
        raise ValueError("frozen full queue SHA256 changed")

    split = json.loads(args.split_manifest.read_text(encoding="utf-8"))
    queue = json.loads(args.queue.read_text(encoding="utf-8"))
    qmap = {row["bound_pdb"].lower(): row for row in queue}
    mod = runpy.run_path(str(args.curation_script), run_name="successor_compute_eligibility")
    prepare_complex = mod["prepare_complex"]

    records = []
    for expected in expected_members(split):
        pdb = expected["pdb_id"]
        try:
            qrow = qmap[pdb]
            nested = args.nested_tar_dir / f"{pdb}.tar.gz"
            if not nested.exists():
                raise FileNotFoundError(f"missing nested tar: {nested}")
            item = prepare_complex(nested, qrow)
            record = validate_prepared(item, expected)
        except Exception as exc:
            record = {
                "pdb_id": pdb,
                "example_id": expected["example_id"],
                "family_id": expected["family_id"],
                "split": expected["split"],
                "eligible": False,
                "failures": [f"{type(exc).__name__}: {exc}"],
            }
        records.append(record)

    failures = [r for r in records if not r["eligible"]]
    summary = {
        "schema_version": 1,
        "status": "PASS_COMPUTE_ELIGIBILITY" if not failures else "FAIL_COMPUTE_ELIGIBILITY_STOP_V0",
        "score_blind": True,
        "model_constructed": False,
        "split_manifest_sha256": EXPECTED_SPLIT_SHA256,
        "queue_sha256": EXPECTED_QUEUE_SHA256,
        "records": len(records),
        "eligible_records": len(records) - len(failures),
        "failed_records": len(failures),
        "train_records": sum(r["split"] == "train" for r in records),
        "development_records": sum(r["split"] == "development" for r in records),
        "guardrail": "Any failure stops V0; no backfill, split change, atom-threshold relaxation, or base-model switch.",
    }
    payload = {"summary": summary, "records": records}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({**summary, "output_sha256": sha256_file(args.output)}, sort_keys=True))
    if failures:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
