"""Freeze stable Zenodo metadata and choose one score-blind BM5 B0 format target.

This script reads a previously downloaded Zenodo record JSON. It performs no
structure parsing and no model scoring. B0 selection excludes tiny placeholder
archives and any BM5 target ID already mentioned in tracked repository text,
then ranks the remaining IDs by a fixed SHA256 seed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

SEED = "pose-intervention-bm5-v0"
MIN_ARCHIVE_BYTES = 1_000_000
EXPECTED_RECORD_ID = 4012018
EXPOSURE_REF = "f24a485a1892159f52f3dd179b1789ffb5dfe57d"
TARGET_RE = re.compile(r"^([A-Za-z0-9]{4})\.tar\.gz$")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def tracked_text(root: Path, ref: str = EXPOSURE_REF) -> str:
    """Read text from one frozen pre-benchmark Git tree, not the moving checkout."""
    names = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", ref], cwd=root, text=True
    ).splitlines()
    chunks = []
    skip_suffixes = {".pt", ".pth", ".zip", ".gz", ".tgz", ".pdf", ".png", ".jpg", ".jpeg"}
    for name in names:
        if Path(name).suffix.lower() in skip_suffixes:
            continue
        try:
            raw = subprocess.check_output(["git", "show", f"{ref}:{name}"], cwd=root)
        except subprocess.CalledProcessError:
            continue
        if b"\x00" in raw:
            continue
        chunks.append(raw.decode("utf-8", errors="ignore").lower())
    return "\n".join(chunks)


def rank(target_id: str) -> str:
    return hashlib.sha256(f"{SEED}|{target_id.upper()}".encode()).hexdigest()


def stable_file_row(row: dict) -> dict:
    key = row["key"]
    match = TARGET_RE.match(key)
    if not match:
        raise ValueError(f"unexpected Zenodo file name: {key}")
    links = row.get("links", {})
    checksum = row.get("checksum")
    if not isinstance(checksum, str) or not checksum.startswith("md5:"):
        raise ValueError(f"missing MD5 checksum for {key}")
    return {
        "target_id": match.group(1).upper(),
        "key": key,
        "size_bytes": int(row["size"]),
        "md5": checksum.removeprefix("md5:"),
        "download_url": links.get("content") or links.get("self"),
    }


def build(raw: bytes, repo_root: Path) -> dict:
    doc = json.loads(raw)
    if int(doc.get("id")) != EXPECTED_RECORD_ID:
        raise ValueError("unexpected Zenodo record ID")
    files = [stable_file_row(row) for row in doc.get("files", [])]
    if len(files) != 231:
        raise ValueError(f"expected 231 record files, got {len(files)}")
    ids = [row["target_id"] for row in files]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate target IDs in Zenodo record")

    corpus = tracked_text(repo_root)
    for row in files:
        row["placeholder_or_tiny"] = row["size_bytes"] < MIN_ARCHIVE_BYTES
        # Conservative direct exposure screen. Formal sequence/domain homology is
        # intentionally deferred to B1 after source-format feasibility succeeds.
        row["direct_repo_id_exposure"] = row["target_id"].lower() in corpus
        row["rank_sha256"] = rank(row["target_id"])

    eligible = [
        row for row in files
        if not row["placeholder_or_tiny"] and not row["direct_repo_id_exposure"]
    ]
    eligible.sort(key=lambda r: (r["rank_sha256"], r["target_id"]))
    if not eligible:
        raise RuntimeError("no B0 source-format target remains after score-blind filters")
    chosen = eligible[0]
    return {
        "schema_version": 1,
        "status": "B0_SOURCE_METADATA_FROZEN_NO_MODEL_SCORING",
        "source": {
            "zenodo_record_id": EXPECTED_RECORD_ID,
            "doi": doc.get("doi"),
            "title": doc.get("metadata", {}).get("title"),
            "raw_metadata_sha256": sha256_bytes(raw),
            "file_count": len(files),
            "total_bytes": sum(r["size_bytes"] for r in files),
        },
        "selection": {
            "seed": SEED,
            "minimum_archive_bytes": MIN_ARCHIVE_BYTES,
            "direct_exposure_rule": "exclude target IDs mentioned anywhere in the frozen pre-benchmark Git tree",
            "direct_exposure_git_ref": EXPOSURE_REF,
            "formal_homology_screen_deferred_to_B1": True,
            "eligible_count": len(eligible),
            "chosen_b0_target": chosen,
        },
        "counts": {
            "placeholder_or_tiny": sum(r["placeholder_or_tiny"] for r in files),
            "direct_repo_id_exposure": sum(r["direct_repo_id_exposure"] for r in files),
            "eligible": len(eligible),
        },
        "files": sorted(files, key=lambda r: r["target_id"]),
        "scope": {
            "model_scores_read": False,
            "successor_training_authorized": False,
            "original_pr5_validation_used": False,
            "original_final_holdout_used": False,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw-metadata", type=Path, required=True)
    ap.add_argument("--repo-root", type=Path, default=Path("."))
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    raw = args.raw_metadata.read_bytes()
    result = build(raw, args.repo_root.resolve())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(canonical_json(result) + "\n", encoding="utf-8")
    print(canonical_json({
        "status": result["status"],
        "chosen_b0_target": result["selection"]["chosen_b0_target"]["target_id"],
        "eligible_count": result["selection"]["eligible_count"],
        "output_sha256": sha256_bytes(args.output.read_bytes()),
    }))


if __name__ == "__main__":
    main()
