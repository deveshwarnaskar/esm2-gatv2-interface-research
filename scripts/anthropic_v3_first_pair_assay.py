"""Frozen, 16-design raw assay feasibility screen; no source final adjudication."""

from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path

import pandas as pd

from anthropic_v3_metadata_screen import get_archive, table


DESIGN_COLUMNS = [
    "uuid", "target", "adaptyv_binding", "twist_binding",
    "adaptyv_expression", "twist_expression_mg_per_mL",
    "twist_sec_pct_main_peak", "adaptyv_kd_nM", "twist_kd_nM",
]
WETLAB_COLUMNS = ["uuid", "twist_on_plate", "twist_measured"]


def label(row: dict) -> str:
    a, t = row["adaptyv_binding"], row["twist_binding"]
    on_plate = row["twist_on_plate"] is True and row["twist_measured"] is True
    if a == t == "binder" and on_plate:
        return "both_bind"
    if a == t == "non_binder" and on_plate:
        return "neither_bind"
    return "not_strictly_comparable"


def clean(value):
    if pd.isna(value):
        return None
    if hasattr(value, "item"):
        value = value.item()
    return value


def assay(path: Path, geometry: dict) -> dict:
    selected = [p for p in geometry["pairs"] if p["pass_fixed_backbone_pose_gate"]]
    if len(geometry["pairs"]) != 15 or len(selected) != 8:
        raise ValueError("geometry cohort differs from frozen 15/8 screen")
    uuids = [u for p in selected for u in p["uuids"]]
    if len(set(uuids)) != 16:
        raise ValueError("expected 16 distinct frozen UUIDs")
    with zipfile.ZipFile(path) as archive:
        design = table(archive, "tables/design_summary.parquet", DESIGN_COLUMNS)
        wetlab = table(archive, "tables/wetlab/summary.parquet", WETLAB_COLUMNS)
    if design.uuid.duplicated().any() or wetlab.uuid.duplicated().any():
        raise ValueError("duplicate design/wetlab UUID")
    joined = design.merge(wetlab, on="uuid", validate="one_to_one")
    cases = joined.loc[joined.uuid.isin(uuids)]
    if len(cases) != 16:
        raise ValueError("missing frozen assay UUID")
    by_uuid = {}
    for record in cases.to_dict(orient="records"):
        data = {key: clean(value) for key, value in record.items()}
        data["strict_vendor_category"] = label(data)
        by_uuid[data["uuid"]] = data
    pairs = []
    for geometry_pair in selected:
        a, b = (by_uuid[u] for u in geometry_pair["uuids"])
        if a["target"] != b["target"] or a["target"] != geometry_pair["target"]:
            raise ValueError("target mismatch against frozen geometry pair")
        contrast = {a["strict_vendor_category"], b["strict_vendor_category"]} == {
            "both_bind", "neither_bind"
        }
        pairs.append({
            "target": geometry_pair["target"],
            "uuids": geometry_pair["uuids"],
            "sequence_differences": geometry_pair["sequence_differences"],
            "strict_vendor_contrast": contrast,
            "source_target_construct_and_assay_equivalence": "UNVERIFIED",
            "members": [a, b],
        })
    return {
        "protocol": "ANTHROPIC_V3_FIRST_PAIR_ASSAY_FREEZE_20261007",
        "geometry_artifact_sha256": "1549049d0b69573574042871186989903a9eb37e998230903be9121ed6b4889a",
        "n_geometry_pass": len(selected),
        "n_strict_vendor_contrast": sum(p["strict_vendor_contrast"] for p in pairs),
        "pairs": pairs,
        "interpretation": "Eight predetermined multi-residue pairs; case-level vendor data only. Not a per-position mutation effect or independent-family confirmation.",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    get_archive(args.archive, args.download)
    geometry = json.loads(args.geometry.read_text())
    result = assay(args.archive, geometry)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
