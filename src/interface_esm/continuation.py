"""Run the registered diagnosis in order, with a fail-closed data preflight.

PURPOSE: Give a new researcher one resumable entry point for cohort -> tests ->
Stage A -> Stage B -> Stage C. The final holdout is never passed to a scorer here.
INPUT: Pinned PINDER index/metadata, historical manifests, selected PDB cache.
OUTPUT: A write-once cohort manifest, test evidence and diagnosis protocol/runs.
PREREQUISITES: SHA256, immutable files, train/validation/test separation, PyTorch.
STUDY LOOP: (1) Read cohort.py's component rule; draw a historical bridge.
(2) Predict which files this preflight rejects before running it.
(3) Read diagnosis.py's three loops and count unique configurations.
(4) Trace one masked residue in training/diagnostic.py; explain why the final
test split is not requested during model selection.
SOURCE: docs/LEARNING_PATH.md; https://github.com/pinder-org/pinder

This entry point does not manufacture data or relax the minimum cohort size.
It is safe to rerun only with the identical source/protocol; new scientific
choices require a new study directory and a documented amendment.
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys

from .data.cohort import INDEX_SHA, METADATA_SHA, curate, file_sha, write_evidence_once
from .data.dataset import read_manifest, canonical_json, digest
from .diagnosis import run


MINIMUM = {"train": 200, "val": 30, "test": 30}
COUNTS = (640, 120, 120)


def preflight(index, metadata, historical, *, index_sha=INDEX_SHA, metadata_sha=METADATA_SHA):
    """Verify bytes and old split manifests before creating any new experiment.

    Example: a same-named but different index file is not the pinned 2024-02
    release. Checking its SHA256 catches that error before downloads or fitting.
    The historic manifests are also validated by their embedded content hashes.
    """
    paths = [Path(index), Path(metadata), *(Path(p) for p in historical)]
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError("Required PINDER/historical files missing: " + ", ".join(missing))
    if Path(metadata) != Path(index).with_name("metadata.parquet"):
        raise ValueError("metadata.parquet must sit beside the pinned index")
    observed = {"index_sha256": file_sha(index), "metadata_sha256": file_sha(metadata)}
    if observed["index_sha256"] != index_sha or observed["metadata_sha256"] != metadata_sha:
        raise ValueError("PINDER index/metadata checksum mismatch; no cohort was created")
    observed["historical_manifest_hashes"] = [
        read_manifest(p)["sha256"] for p in historical
    ]
    return observed


def locked_manifest(path, hashes, requested=COUNTS):
    """Check a reused cohort without changing its records or computing test scores."""
    document = read_manifest(path)
    metadata = document["payload"]["metadata"]
    for key in ("index_sha256", "metadata_sha256", "historical_manifest_hashes"):
        if metadata.get(key) != hashes[key]:
            raise ValueError(f"Locked manifest has a different {key}")
    if metadata.get("requested") != list(requested):
        raise ValueError("Locked manifest uses a different pre-filter budget")
    retained = metadata.get("counts", {})
    if any(retained.get(split, 0) < minimum for split, minimum in MINIMUM.items()):
        raise ValueError("Locked manifest does not meet the cohort minimum")
    return document


def continue_study(index, cache, manifest, study, historical, *,
                   preflight_only=False, integration_tests=False,
                   proteinmpnn_dir=None, counts=COUNTS):
    """Resume exact protocol; keep old failures and results under their own names."""
    counts = tuple(counts)
    if (len(counts) != 3 or any(not isinstance(n, int) for n in counts)
            or any(n < MINIMUM[split] for n, split in zip(counts, MINIMUM))):
        raise ValueError("Candidate budget must meet 200/30/30 before filtering")
    index, cache, manifest, study = map(Path, (index, cache, manifest, study))
    hashes = preflight(index, index.with_name("metadata.parquet"), historical)
    if preflight_only:
        print(canonical_json({"status": "source files verified", "requested": list(counts), **hashes}))
        return None
    study.mkdir(parents=True, exist_ok=True)
    write_evidence_once(study / "source_preflight.json", {"requested": list(counts), **hashes})
    if not manifest.exists():
        curate(index, cache, manifest, historical, counts=counts)
    document = locked_manifest(manifest, hashes, counts)
    write_evidence_once(
        study / "cohort_freeze.json",
        {"manifest_sha256": document["sha256"],
         "counts": document["payload"]["metadata"]["counts"],
         "requested": list(counts)},
    )
    environment = os.environ.copy()
    if integration_tests:
        environment.update(RUN_PRETRAINED="1", RUN_REAL_DATA="1")
    if proteinmpnn_dir:
        root = Path(proteinmpnn_dir)
        if not all((root / name).is_file() for name in
                   ("protein_mpnn_utils.py", "v_48_020.pt")):
            raise FileNotFoundError("Official ProteinMPNN source and weight missing")
        environment["PROTEINMPNN_DIR"] = str(root.resolve())
    completed = subprocess.run(
        [sys.executable, "-m", "pytest", "-q", "-rs"],
        text=True, capture_output=True, check=False, env=environment,
    )
    report = {"command": [sys.executable, "-m", "pytest", "-q", "-rs"],
              "returncode": completed.returncode,
              "integration_tests_requested": integration_tests,
              "proteinmpnn_test_requested": bool(proteinmpnn_dir),
              "stdout": completed.stdout, "stderr": completed.stderr}
    write_evidence_once(
        study / ("test_report_" + digest(report)[:12] + ".json"), report
    )
    if completed.returncode:
        raise RuntimeError("Full test suite failed; diagnosis was not started")
    decision = run(manifest, study)
    write_evidence_once(study / "continuation_summary.json",
                        {"manifest_sha256": document["sha256"], "decision": decision,
                         "final_holdout_evaluated": False})
    return decision


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", required=True, type=Path)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--study", required=True, type=Path)
    parser.add_argument("--historical", nargs="+", required=True, type=Path)
    parser.add_argument("--counts", nargs=3, type=int, default=COUNTS,
                        metavar=("TRAIN", "VAL", "TEST"),
                        help="Recorded pre-filter budget; amend only after a preserved data failure")
    parser.add_argument("--preflight-only", action="store_true")
    parser.add_argument("--integration-tests", action="store_true",
                        help="Run the pretrained ESM and pinned network-backed PINDER checks")
    parser.add_argument("--proteinmpnn-dir", type=Path,
                        help="Also enable the official ProteinMPNN source/weight check")
    args = parser.parse_args()
    try:
        continue_study(
            args.index, args.cache, args.manifest, args.study, args.historical,
            preflight_only=args.preflight_only,
            integration_tests=args.integration_tests,
            proteinmpnn_dir=args.proteinmpnn_dir,
            counts=tuple(args.counts),
        )
    except (FileNotFoundError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
