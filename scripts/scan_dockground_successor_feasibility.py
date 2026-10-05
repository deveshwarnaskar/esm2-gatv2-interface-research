"""Score-blind Dockground matched-pose availability scan for the successor pilot.

This reuses the reviewed Dockground physical curation implementation from
``run_dockground_proteinmpnn_pilot.py`` but never constructs or scores a model.
Candidates are consumed in a frozen queue order after a conservative exposure
exclusion and the scan stops at the predeclared number of physical passes.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
import runpy

import torch

_PREPARE_COMPLEX = None
_NCCO_PAIR_MINIMA = None
_NESTED_TAR_DIR: Path | None = None
_THRESHOLD: float | None = None


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _init_worker(curation_script: str, nested_tar_dir: str, threshold: float) -> None:
    global _PREPARE_COMPLEX, _NCCO_PAIR_MINIMA, _NESTED_TAR_DIR, _THRESHOLD
    torch.set_num_threads(1)
    mod = runpy.run_path(curation_script, run_name="dockground_successor_feasibility_worker")
    _PREPARE_COMPLEX = mod["prepare_complex"]
    _NCCO_PAIR_MINIMA = mod["_ncco_pair_minima"]
    _NESTED_TAR_DIR = Path(nested_tar_dir)
    _THRESHOLD = float(threshold)


def _scan_one(qrow: dict) -> dict:
    if _PREPARE_COMPLEX is None or _NCCO_PAIR_MINIMA is None or _NESTED_TAR_DIR is None or _THRESHOLD is None:
        raise RuntimeError("worker was not initialized")
    pdb = qrow["bound_pdb"].lower()
    record = {
        "queue_rank": int(qrow["queue_rank"]),
        "pdb_id": pdb,
        "selection_sha256": qrow["selection_sha256"],
        "conservatively_exposed": False,
        "model_scored_in_this_scan": False,
        "minimum_ncco_threshold_angstrom": _THRESHOLD,
    }
    try:
        item = _PREPARE_COMPLEX(_NESTED_TAR_DIR / f"{pdb}.tar.gz", qrow)
        manifest = item.manifest_row
        gplus, gminus = _NCCO_PAIR_MINIMA(item.pair, item.wrong_pair)
        record.update({
            "original_wrong_pose_gates_passed": True,
            "nested_tar_sha256": manifest["nested_tar_sha256"],
            "receptor_pdb_sha256": manifest["receptor_pdb_sha256"],
            "decoy_pdb_sha256": manifest["decoy_pdb_sha256"],
            "target_length": manifest["target_length"],
            "binder_length": manifest["binder_length"],
            "design_positions_zero_based": manifest["design_positions_zero_based"],
            "reference_ca_interface": manifest["reference_ca_interface"],
            "wrong_pose": manifest["wrong_pose"],
            "gplus_minimum_ncco_distance_angstrom": float(gplus),
            "gminus_minimum_ncco_distance_angstrom": float(gminus),
        })
        record["symmetric_ncco_passed"] = bool(gplus >= _THRESHOLD and gminus >= _THRESHOLD)
        if record["symmetric_ncco_passed"]:
            record["status"] = "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES"
        else:
            record["status"] = "FAIL_SYMMETRIC_NCCO"
            record["reason"] = (
                f"N/CA/C/O minimum distance below {_THRESHOLD:.6f} A: "
                f"G+={gplus:.6f}, G-={gminus:.6f}")
    except Exception as exc:
        record["original_wrong_pose_gates_passed"] = False
        record["symmetric_ncco_passed"] = False
        record["status"] = "FAIL_ORIGINAL_DOCKGROUND_GATES_OR_PARSE"
        record["reason"] = f"{type(exc).__name__}: {exc}"
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--queue", type=Path, required=True)
    parser.add_argument("--nested-tar-dir", type=Path, required=True)
    parser.add_argument("--exposed-pdbs", type=Path, required=True)
    parser.add_argument("--out-root", type=Path, required=True)
    parser.add_argument("--target-passes", type=int, default=48)
    parser.add_argument("--minimum-ncco-distance", type=float, default=1.5)
    parser.add_argument("--curation-script", type=Path,
                        default=Path("scripts/run_dockground_proteinmpnn_pilot.py"))
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--max-tasks-per-child", type=int, default=8,
                        help="Recycle curation workers to bound parser/tensor memory")
    args = parser.parse_args()
    if args.target_passes <= 0 or args.minimum_ncco_distance <= 0:
        parser.error("target-passes and minimum-ncco-distance must be positive")
    if args.workers <= 0 or args.max_tasks_per_child <= 0:
        parser.error("workers and max-tasks-per-child must be positive")

    queue_bytes = args.queue.read_bytes()
    queue = json.loads(queue_bytes)
    if not isinstance(queue, list) or not queue:
        raise ValueError("nonempty score-blind Dockground queue required")
    exposed_bytes = args.exposed_pdbs.read_bytes()
    exposed = {x.strip().lower() for x in exposed_bytes.decode().splitlines() if x.strip()}
    if not exposed:
        raise ValueError("nonempty conservative exposure list required")

    rows = []
    work = []
    for qrow in queue:
        pdb = qrow["bound_pdb"].lower()
        if pdb in exposed:
            rows.append({
                "queue_rank": int(qrow["queue_rank"]),
                "pdb_id": pdb,
                "selection_sha256": qrow["selection_sha256"],
                "conservatively_exposed": True,
                "model_scored_in_this_scan": False,
                "status": "SKIP_CONSERVATIVE_EXPOSURE",
                "reason": "predeclared exposed Dockground queue member",
            })
        else:
            work.append(qrow)

    passed = 0
    examined = 0
    stopping_reason = "EXHAUSTED_UNEXPOSED_QUEUE"
    ctx = mp.get_context("fork")
    pool = ctx.Pool(
        processes=args.workers,
        initializer=_init_worker,
        initargs=(str(args.curation_script), str(args.nested_tar_dir), float(args.minimum_ncco_distance)),
        maxtasksperchild=args.max_tasks_per_child,
    )
    try:
        for record in pool.imap(_scan_one, work, chunksize=1):
            rows.append(record)
            examined += 1
            if record["status"] == "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES":
                passed += 1
            if examined % 10 == 0 or passed == args.target_passes:
                print(canonical_json({
                    "processed_unexposed": examined,
                    "pass_all_unexposed": passed,
                }), flush=True)
            if passed >= args.target_passes:
                stopping_reason = f"TARGET_{args.target_passes}_PHYSICAL_PASSES_REACHED"
                pool.terminate()
                break
        else:
            pool.close()
    finally:
        pool.join()

    rows.sort(key=lambda r: r["queue_rank"])
    counts = Counter(row["status"] for row in rows)
    pass_rows = [r for r in rows if r["status"] == "PASS_ALL_SCORE_BLIND_PHYSICAL_GATES"]
    summary = {
        "schema_version": 1,
        "status": "score-blind physical feasibility scan; no model score computed",
        "queue_sha256": sha256_bytes(queue_bytes),
        "exposed_pdbs_sha256": sha256_bytes(exposed_bytes),
        "queue_records": len(queue),
        "conservatively_exposed_count": len(exposed),
        "unexposed_records_available": len(work),
        "unexposed_records_examined_in_queue_order": examined,
        "target_physical_passes": args.target_passes,
        "pass_all_physical_gates_unexposed": len(pass_rows),
        "stopping_reason": stopping_reason,
        "minimum_ncco_threshold_angstrom": float(args.minimum_ncco_distance),
        "worker_count": args.workers,
        "max_tasks_per_child": args.max_tasks_per_child,
        "counts_by_status_among_recorded_rows": dict(sorted(counts.items())),
        "last_examined_queue_rank": max((r["queue_rank"] for r in rows if not r["conservatively_exposed"]), default=None),
        "unexposed_pass_pdb_ids_in_queue_order": [r["pdb_id"] for r in pass_rows],
        "guardrails": [
            "No ProteinMPNN or successor probabilities were constructed or scored.",
            "Exposed queue members are excluded before physical feasibility is inspected.",
            "Selection consumes completed records strictly in frozen queue order; worker prefetch cannot change inclusion.",
            "The scan stops at the predeclared physical-pass target or queue exhaustion.",
            "Physical passage does not establish family independence, binding energetics, model utility, or novelty.",
            "The original PR #5 validation and final holdout are not inputs to this scan.",
        ],
    }

    args.out_root.mkdir(parents=True, exist_ok=True)
    with (args.out_root / "scan_records.jsonl").open("w", encoding="utf-8") as handle:
        for row in rows:
            handle.write(canonical_json(row) + "\n")
    (args.out_root / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(canonical_json(summary), flush=True)


if __name__ == "__main__":
    main()
