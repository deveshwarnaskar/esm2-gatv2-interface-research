"""Score-blind source eligibility screen for Anthropic binder release v1.0.

The output contains aggregate coverage and lineage counts only. It does not
inspect binder_final, K_D, vendor hit labels, co-fold scores, or variant scores.
Shared lineage is a candidate for subsequent backbone/pose coordinate auditing,
never proof of fixed-backbone mutation pairs.
"""

from __future__ import annotations

import argparse
import hashlib
import io
import json
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd


ARCHIVE_SHA256 = "bb7d45f9957bee70e715191566577d59e69363e42f18981aa96468b4b6547dec"
ARCHIVE_URL = (
    "https://huggingface.co/datasets/Anthropic/claude-protein-binder-design/"
    "resolve/9e1b816/protein_binder_design_data_release_docs_tables.zip?download=true"
)


def get_archive(path: Path, download: bool) -> str:
    if download and not path.exists():
        with urllib.request.urlopen(ARCHIVE_URL, timeout=120) as response, path.open("wb") as output:
            while chunk := response.read(1 << 20):
                output.write(chunk)
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(1 << 20):
            digest.update(chunk)
    actual = digest.hexdigest()
    if actual != ARCHIVE_SHA256:
        raise ValueError(f"source archive checksum mismatch: {actual}")
    return actual


def table(archive: zipfile.ZipFile, suffix: str, columns: list[str]) -> pd.DataFrame:
    paths = [name for name in archive.namelist() if name.endswith(suffix)]
    if len(paths) != 1:
        raise ValueError(f"expected exactly one {suffix}, found {paths}")
    return pd.read_parquet(io.BytesIO(archive.read(paths[0])), columns=columns)


def screen(path: Path) -> dict:
    with zipfile.ZipFile(path) as archive:
        design = table(
            archive,
            "tables/design_summary.parquet",
            ["uuid", "target", "sequence", "design_model_status", "twist_expression_mg_per_mL"],
        )
        steps = table(
            archive,
            "tables/insilico/provenance_steps.parquet",
            ["uuid", "step_index", "ancestor_design_id"],
        )
        wetlab = table(
            archive,
            "tables/wetlab/summary.parquet",
            ["uuid", "twist_on_plate", "twist_measured", "twist_mouse_antigen", "twist_cyno_antigen"],
        )

    if design.uuid.duplicated().any() or wetlab.uuid.duplicated().any():
        raise ValueError("nonunique design or wetlab UUID")
    if len(design) != 1440:
        raise ValueError(f"unexpected design count: {len(design)}")
    merged = design.merge(wetlab, on="uuid", validate="one_to_one")
    if len(merged) != len(design):
        raise ValueError("incomplete wetlab join")
    measured = merged.twist_measured.fillna(False).astype(bool)
    human = measured & merged.twist_on_plate.fillna(False).astype(bool)
    mouse = human & merged.twist_mouse_antigen.notna()
    cyno = human & merged.twist_cyno_antigen.notna()

    first = steps.loc[steps.step_index.eq(0), ["uuid", "ancestor_design_id"]]
    if first.uuid.duplicated().any():
        raise ValueError("multiple first provenance steps for one design")
    lineage = design.merge(first, on="uuid", how="left", validate="one_to_one")
    grouped = lineage.dropna(subset=["ancestor_design_id"]).groupby(
        ["target", "ancestor_design_id"], dropna=True
    )
    candidate = grouped.agg(n_designs=("uuid", "nunique"), n_sequences=("sequence", "nunique"))
    candidate = candidate.loc[(candidate.n_designs > 1) & (candidate.n_sequences > 1)]
    by_target = merged.assign(
        human_measured=human, mouse_assayed=mouse, cyno_assayed=cyno
    ).groupby("target").agg(
        designs=("uuid", "count"),
        human_measured=("human_measured", "sum"),
        mouse_assayed=("mouse_assayed", "sum"),
        cyno_assayed=("cyno_assayed", "sum"),
    )
    return {
        "protocol": "ANTHROPIC_BINDER_V3_METADATA_ENDPOINT_FREEZE_20261007",
        "source_archive_sha256": ARCHIVE_SHA256,
        "counts": {
            "designs": int(len(design)),
            "human_measured": int(human.sum()),
            "human_and_mouse_assayed": int(mouse.sum()),
            "human_and_cyno_assayed": int(cyno.sum()),
            "human_and_either_ortholog_assayed": int((mouse | cyno).sum()),
            "candidate_shared_ancestor_groups": int(len(candidate)),
            "candidate_shared_ancestor_designs": int(candidate.n_designs.sum()),
            "designs_without_first_step": int(lineage.ancestor_design_id.isna().sum()),
        },
        "by_target_coverage": by_target.astype(int).to_dict(orient="index"),
        "interpretation": (
            "Metadata coverage only. Same ancestor is not verified same backbone/pose. "
            "Ortholog antigen presence does not establish fit quality or binding. "
            "No design labels or per-case scores were inspected."
        ),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    get_archive(args.archive, args.download)
    result = screen(args.archive)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
