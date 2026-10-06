"""Deterministic, score-blind first-pair geometry screen under the V3 gate.

Only source design-model structures and source manifest checksums are used.
Binder/target labels and predicted co-fold scores are never read.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import gemmi
import numpy as np
import pandas as pd

from anthropic_v3_metadata_screen import get_archive, table


SOURCE_REF = "9e1b816"
BASE = "https://huggingface.co/datasets/Anthropic/claude-protein-binder-design/resolve/"
STATUSES = {
    "ordered_sequence_all_atom",
    "ordered_sequence_backbone",
    "ordered_sequence_threaded_on_design_backbone",
}
MAX_BYTES = 50 * 1024 * 1024


def manifest() -> tuple[pd.DataFrame, str]:
    # The small docs/tables archive omits the separate structure index.
    # Resolve that index at the same immutable source ref as the archive.
    url = BASE + SOURCE_REF + "/data/manifests/structures_manifest.csv"
    with urllib.request.urlopen(url, timeout=120) as stream:
        contents = stream.read(32 * 1024 * 1024 + 1)
    if len(contents) > 32 * 1024 * 1024:
        raise ValueError("structure manifest exceeds 32 MiB retrieval cap")
    digest = hashlib.sha256(contents).hexdigest()
    return pd.read_csv(
        io.BytesIO(contents),
        usecols=["uuid", "rel_path", "file", "bytes", "sha256"],
        dtype={"uuid": str, "rel_path": str, "file": str, "sha256": str},
    ), digest


def choose_pairs(design: pd.DataFrame, steps: pd.DataFrame, files: pd.DataFrame) -> tuple[list[dict], list[str]]:
    first = steps.loc[steps.step_index.eq(0), ["uuid", "ancestor_design_id"]]
    if first.uuid.duplicated().any():
        raise ValueError("duplicated first lineage step")
    models = files.loc[files.file.eq("designed.cif")]
    if models.uuid.duplicated().any():
        raise ValueError("duplicated design models")
    data = design.merge(first, on="uuid", how="left", validate="one_to_one")
    data = data.merge(models, on="uuid", how="inner", validate="one_to_one")
    data = data.loc[data.design_model_status.isin(STATUSES) & data.target.ne("Mature GDF-8")]
    output = []
    missing = []
    targets = sorted(t for t in design.target.unique() if t != "Mature GDF-8")
    for target in targets:
        subset = data.loc[data.target.eq(target)].dropna(subset=["ancestor_design_id"])
        pairs = []
        for ancestor, group in subset.groupby("ancestor_design_id", sort=True):
            rows = group.sort_values("uuid").drop_duplicates("sequence", keep="first")
            if len(rows) >= 2:
                a, b = rows.iloc[0].to_dict(), rows.iloc[1].to_dict()
                pairs.append((str(ancestor), a, b))
        if not pairs:
            missing.append(target)
            continue
        ancestor, a, b = sorted(pairs, key=lambda p: p[0])[0]
        output.append({"target": target, "ancestor_design_id": ancestor, "a": a, "b": b})
    if sum(int(row[k]["bytes"]) for row in output for k in ("a", "b")) > MAX_BYTES:
        raise ValueError("selected source structures exceed frozen 50 MiB download cap")
    return output, missing


def download_model(row: dict, cache: Path) -> Path:
    rel = str(row["rel_path"]).lstrip("/")
    if rel.startswith("data/"):
        rel = rel[5:]
    if not rel.startswith("designs/") or not rel.endswith("/insilico/designed.cif"):
        raise ValueError(f"unexpected design-model manifest path: {rel}")
    out = cache / (str(row["uuid"]) + ".cif")
    url = BASE + SOURCE_REF + "/data/" + urllib.parse.quote(rel, safe="/")
    with urllib.request.urlopen(url, timeout=120) as stream:
        contents = stream.read(int(row["bytes"]) + 1)
    if len(contents) != int(row["bytes"]):
        raise ValueError(f"size mismatch for {rel}: {len(contents)}")
    digest = hashlib.sha256(contents).hexdigest()
    if digest != str(row["sha256"]):
        raise ValueError(f"SHA-256 mismatch for {rel}: {digest}")
    out.write_bytes(contents)
    return out


def coords(path: Path, binder: bool) -> tuple[dict[tuple, np.ndarray], dict[tuple, np.ndarray]]:
    structure = gemmi.read_structure(str(path))
    model = structure[0]
    backbone = {}
    ca = {}
    for chain in model:
        if (chain.name == "A") != binder:
            continue
        for residue in chain:
            local = {}
            for atom in residue:
                if atom.name in {"N", "CA", "C", "O"} and atom.name not in local:
                    if str(atom.altloc) in ("\x00", " ", "A"):
                        local[atom.name] = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
            if len(local) != 4:
                continue
            key = (chain.name, residue.seqid.num, str(residue.seqid.icode))
            ca[key] = local["CA"]
            for atom in ("N", "CA", "C", "O"):
                backbone[key + (atom,)] = local[atom]
    return backbone, ca


def fit(x: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    xbar, ybar = x.mean(axis=0), y.mean(axis=0)
    u, _, vt = np.linalg.svd((x - xbar).T @ (y - ybar))
    reflect = np.eye(3)
    reflect[-1, -1] = np.sign(np.linalg.det(u @ vt))
    rotation = u @ reflect @ vt
    translation = ybar - xbar @ rotation
    rmsd = float(np.sqrt(np.mean(np.sum((x @ rotation + translation - y) ** 2, axis=1))))
    return rotation, translation, rmsd


def measure(pair: dict, a_path: Path, b_path: Path) -> dict:
    a, b = pair["a"], pair["b"]
    out = {
        "target": pair["target"],
        "ancestor_design_id": pair["ancestor_design_id"],
        "uuids": [str(a["uuid"]), str(b["uuid"])],
        "manifest_paths": [str(a["rel_path"]), str(b["rel_path"])],
        "manifest_sha256": [str(a["sha256"]), str(b["sha256"])],
        "design_model_status": [str(a["design_model_status"]), str(b["design_model_status"])],
    }
    seq_a, seq_b = str(a["sequence"]), str(b["sequence"])
    out["sequence_differences"] = sum(x != y for x, y in zip(seq_a, seq_b)) if len(seq_a) == len(seq_b) else None
    reasons = []
    ab, ac = coords(a_path, True)
    bb, bc = coords(b_path, True)
    at, _ = coords(a_path, False)
    bt, _ = coords(b_path, False)
    out["binder_backbone_atoms"] = [len(ab), len(bb)]
    if len(seq_a) != len(seq_b) or not ab or set(ab) != set(bb) or len(ac) != len(seq_a):
        reasons.append("BINDER_BACKBONE_INCOMPLETE_OR_MISMATCHED")
    target_keys = sorted(set(at) & set(bt))
    out["target_matched_atoms"] = len(target_keys)
    if len(target_keys) < 50:
        reasons.append("TARGET_MATCH_LT50_ATOMS")
    if not reasons:
        binder_keys = sorted(ab)
        _, _, local_rmsd = fit(np.array([ab[k] for k in binder_keys]), np.array([bb[k] for k in binder_keys]))
        rotation, translation, target_rmsd = fit(
            np.array([at[k] for k in target_keys]), np.array([bt[k] for k in target_keys])
        )
        ca_keys = sorted(ac)
        x, y = np.array([ac[k] for k in ca_keys]), np.array([bc[k] for k in ca_keys])
        pose_rmsd = float(np.sqrt(np.mean(np.sum((x @ rotation + translation - y) ** 2, axis=1))))
        out.update(binder_local_rmsd_A=local_rmsd, target_rmsd_A=target_rmsd, binder_pose_rmsd_A=pose_rmsd)
        if local_rmsd > 0.5:
            reasons.append("BINDER_LOCAL_RMSD_GT0P5")
        if target_rmsd > 2.0:
            reasons.append("TARGET_RMSD_GT2")
        if pose_rmsd > 2.0:
            reasons.append("BINDER_POSE_RMSD_GT2")
    out["pass_fixed_backbone_pose_gate"] = not reasons
    out["rejection_reasons"] = reasons
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    get_archive(args.archive, args.download)
    with zipfile.ZipFile(args.archive) as archive:
        design = table(archive, "tables/design_summary.parquet", ["uuid", "target", "sequence", "design_model_status"])
        steps = table(archive, "tables/insilico/provenance_steps.parquet", ["uuid", "step_index", "ancestor_design_id"])
    files, manifest_digest = manifest()
    pairs, missing = choose_pairs(design, steps, files)
    args.cache.mkdir(parents=True, exist_ok=True)
    results = []
    for pair in pairs:
        a = download_model(pair["a"], args.cache)
        b = download_model(pair["b"], args.cache)
        results.append(measure(pair, a, b))
    payload = {
        "protocol": "ANTHROPIC_V3_BACKBONE_PAIR_GATE_20261007",
        "source_archive_sha256": "bb7d45f9957bee70e715191566577d59e69363e42f18981aa96468b4b6547dec",
        "source_manifest_ref": SOURCE_REF,
        "source_manifest_sha256": manifest_digest,
        "targets_with_no_metadata_pair": missing,
        "n_pairs": len(results),
        "n_pass": sum(bool(x["pass_fixed_backbone_pose_gate"]) for x in results),
        "pairs": results,
        "interpretation": "Score-blind first-pair geometry only; no assay labels or model scores inspected.",
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
