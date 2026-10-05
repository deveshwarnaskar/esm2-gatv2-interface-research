"""Build the frozen successor-pilot feature cache and binder-only P0 outputs.

This is the first model-scoring stage after all split/config/eligibility gates are
frozen. It computes only the pinned full-backbone ProteinMPNN binder-only
conditional distribution; no successor residual is constructed or trained.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import runpy

import torch

from interface_esm.baselines import AA_ORDER
from interface_esm.proteinmpnn import ProteinMPNNBackboneConditional
try:
    from scripts.audit_successor_compute_eligibility import (
        EXPECTED_QUEUE_SHA256,
        EXPECTED_SPLIT_SHA256,
        expected_members,
        validate_prepared,
    )
except ModuleNotFoundError:  # direct `python scripts/...py` execution
    from audit_successor_compute_eligibility import (
        EXPECTED_QUEUE_SHA256,
        EXPECTED_SPLIT_SHA256,
        expected_members,
        validate_prepared,
    )

EXPECTED_CONFIG_SHA256 = "2f9920be375675a1f00d5ac48928b19dc6dd1d58050c2b3a0e65e7e0799dae77"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def build_cache_record(item, expected: dict, base_runner) -> dict:
    audit = validate_prepared(item, expected)
    if not audit["eligible"]:
        raise ValueError(f"compute eligibility changed for {expected['pdb_id']}: {audit['failures']}")
    physical = expected["physical"]
    design_positions = torch.tensor(
        physical["design_positions_zero_based"], dtype=torch.long)
    if not torch.equal(item.binder_mask.nonzero().flatten(), design_positions):
        raise ValueError("reconstructed binder mask differs from frozen design positions")

    with torch.no_grad():
        base_log_probs = base_runner(item.pair, item.binder_mask, include_target=False).cpu()
    if base_log_probs.shape != (len(design_positions), 20):
        raise ValueError("ProteinMPNN binder-only output has unexpected shape")
    if not torch.isfinite(base_log_probs).all():
        raise ValueError("nonfinite ProteinMPNN binder-only output")

    native_tokens = torch.tensor(
        [AA_ORDER.index(item.pair.binder.sequence[int(i)]) for i in design_positions],
        dtype=torch.long,
    )
    target_ca = item.pair.target.backbone[:, 1].cpu()
    wrong_target_ca = item.wrong_pair.target.backbone[:, 1].cpu()
    binder_design_ca = item.pair.binder.backbone[design_positions, 1].cpu()
    for name, xyz in (
        ("target_ca", target_ca),
        ("wrong_target_ca", wrong_target_ca),
        ("binder_design_ca", binder_design_ca),
    ):
        if xyz.ndim != 2 or xyz.shape[1] != 3 or not torch.isfinite(xyz).all():
            raise ValueError(f"invalid {name}")

    return {
        "pdb_id": expected["pdb_id"],
        "example_id": expected["example_id"],
        "family_id": expected["family_id"],
        "split": expected["split"],
        "target_sequence": item.pair.target.sequence,
        "binder_sequence_sha256": expected["binder_sequence_sha256"],
        "target_sequence_sha256": expected["target_sequence_sha256"],
        "design_positions_zero_based": design_positions.tolist(),
        "native_tokens": native_tokens.tolist(),
        "base_log_probs": base_log_probs.tolist(),
        "target_ca": target_ca.tolist(),
        "wrong_target_ca": wrong_target_ca.tolist(),
        "binder_design_ca": binder_design_ca.tolist(),
        "source_hashes": {
            "nested_tar_sha256": physical["nested_tar_sha256"],
            "receptor_pdb_sha256": physical["receptor_pdb_sha256"],
            "decoy_pdb_sha256": physical["decoy_pdb_sha256"],
        },
        "wrong_pose_model_index_1based": physical["wrong_pose"]["model_index_1based"],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", type=Path, required=True)
    ap.add_argument("--split-manifest", type=Path, required=True)
    ap.add_argument("--queue", type=Path, required=True)
    ap.add_argument("--nested-tar-dir", type=Path, required=True)
    ap.add_argument("--curation-script", type=Path,
                    default=Path("scripts/run_dockground_proteinmpnn_pilot.py"))
    ap.add_argument("--proteinmpnn-source", type=Path, required=True)
    ap.add_argument("--proteinmpnn-checkpoint", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    if args.output.exists():
        raise FileExistsError("successor pilot cache already exists")
    if sha256_file(args.config) != EXPECTED_CONFIG_SHA256:
        raise ValueError("frozen successor pilot config SHA256 changed")
    if sha256_file(args.split_manifest) != EXPECTED_SPLIT_SHA256:
        raise ValueError("frozen split SHA256 changed")
    if sha256_file(args.queue) != EXPECTED_QUEUE_SHA256:
        raise ValueError("frozen Dockground queue SHA256 changed")

    config = json.loads(args.config.read_text(encoding="utf-8"))
    base_cfg = config["base"]
    if sha256_file(args.proteinmpnn_source) != base_cfg["source_sha256"]:
        raise ValueError("ProteinMPNN source SHA256 changed")
    if sha256_file(args.proteinmpnn_checkpoint) != base_cfg["checkpoint_sha256"]:
        raise ValueError("ProteinMPNN checkpoint SHA256 changed")

    split = json.loads(args.split_manifest.read_text(encoding="utf-8"))
    queue = json.loads(args.queue.read_text(encoding="utf-8"))
    qmap = {row["bound_pdb"].lower(): row for row in queue}
    mod = runpy.run_path(str(args.curation_script), run_name="successor_pilot_cache_curation")
    prepare_complex = mod["prepare_complex"]

    torch.set_num_threads(1)
    base_runner = ProteinMPNNBackboneConditional(
        args.proteinmpnn_source, args.proteinmpnn_checkpoint, device="cpu")
    if base_runner.provenance["source_sha256"] != base_cfg["source_sha256"]:
        raise ValueError("loaded ProteinMPNN source provenance changed")
    if base_runner.provenance["checkpoint_sha256"] != base_cfg["checkpoint_sha256"]:
        raise ValueError("loaded ProteinMPNN checkpoint provenance changed")

    records = []
    for n, expected in enumerate(expected_members(split), start=1):
        pdb = expected["pdb_id"]
        qrow = qmap[pdb]
        item = prepare_complex(args.nested_tar_dir / f"{pdb}.tar.gz", qrow)
        records.append(build_cache_record(item, expected, base_runner))
        print(canonical_json({
            "completed": n,
            "total": 27,
            "pdb_id": pdb,
            "split": expected["split"],
            "n_design": len(records[-1]["design_positions_zero_based"]),
        }), flush=True)

    payload = {
        "schema_version": 1,
        "status": "FROZEN_P0_AND_GEOMETRY_CACHE_NO_SUCCESSOR_TRAINING",
        "config_sha256": EXPECTED_CONFIG_SHA256,
        "split_manifest_sha256": EXPECTED_SPLIT_SHA256,
        "queue_sha256": EXPECTED_QUEUE_SHA256,
        "proteinmpnn_provenance": base_runner.provenance,
        "records": records,
        "scope": {
            "successor_model_constructed": False,
            "successor_training_run": False,
            "original_pr5_validation_used": False,
            "original_final_holdout_used": False,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(canonical_json(payload) + "\n", encoding="utf-8")
    print(canonical_json({
        "status": payload["status"],
        "records": len(records),
        "train_records": sum(r["split"] == "train" for r in records),
        "development_records": sum(r["split"] == "development" for r in records),
        "output_sha256": sha256_file(args.output),
    }), flush=True)


if __name__ == "__main__":
    main()
