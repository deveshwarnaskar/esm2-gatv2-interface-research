#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import json
import re
import shutil
import tarfile
import tempfile
from collections import Counter
from pathlib import Path
from urllib.parse import urlparse
from xml.etree import ElementTree as ET

import requests

PMCID = "PMC10160972"
OA_API = f"https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={PMCID}"
TARGET_LABELS = ("Dataset S07", "Dataset S08", "Dataset S09")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def safe_extract(tf: tarfile.TarFile, dest: Path) -> None:
    root = dest.resolve()
    for member in tf.getmembers():
        target = (dest / member.name).resolve()
        if root not in target.parents and target != root:
            raise RuntimeError(f"unsafe archive member {member.name}")
    tf.extractall(dest)


def normalize_ftp(url: str) -> str:
    prefix = "ftp://ftp.ncbi.nlm.nih.gov"
    if url.startswith(prefix):
        return "https://ftp.ncbi.nlm.nih.gov" + url[len(prefix):]
    return url


def download_oa_package(dest: Path) -> tuple[str, Path]:
    r = requests.get(OA_API, timeout=60)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    links = [el.attrib.get("href", "") for el in root.iter() if el.tag.endswith("link")]
    url = next((normalize_ftp(x) for x in links if x.endswith(".tar.gz")), None)
    if not url:
        raise RuntimeError(f"OA tar.gz not found: {links!r}")
    blob = requests.get(url, timeout=180)
    blob.raise_for_status()
    tar_path = dest / "article.tar.gz"
    tar_path.write_bytes(blob.content)
    return url, tar_path


def local_name_from_href(href: str) -> str:
    return Path(urlparse(href).path).name


def parse_nxml_mapping(extract_root: Path) -> tuple[dict[str, str], str | None]:
    nxmls = list(extract_root.rglob("*.nxml"))
    if not nxmls:
        return {}, None
    nxml = nxmls[0]
    text = nxml.read_text(encoding="utf-8", errors="replace")
    # Record any supplementary-material block whose label/caption contains Dataset S07/S08/S09.
    mapping: dict[str, str] = {}
    try:
        tree = ET.parse(nxml)
        root = tree.getroot()
        for el in root.iter():
            if not el.tag.endswith("supplementary-material"):
                continue
            block_text = " ".join("".join(el.itertext()).split())
            href = ""
            for k, v in el.attrib.items():
                if k.endswith("href"):
                    href = v
            if not href:
                for child in el.iter():
                    for k, v in child.attrib.items():
                        if k.endswith("href"):
                            href = v
            for label in TARGET_LABELS:
                if label.lower() in block_text.lower() and href:
                    mapping[label] = local_name_from_href(href)
    except Exception:
        pass

    # Fallback regex over XML text, preserving nearest dataset label around xlink:href.
    if len(mapping) < len(TARGET_LABELS):
        flat = re.sub(r"\s+", " ", text)
        for label in TARGET_LABELS:
            if label in mapping:
                continue
            m = re.search(
                rf"{re.escape(label)}.{{0,1200}}?(?:xlink:href|href)=\"([^\"]+)\"",
                flat,
                re.I,
            )
            if m:
                mapping[label] = local_name_from_href(m.group(1))
    return mapping, str(nxml.relative_to(extract_root))


def sniff_csv(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8-sig", errors="replace")
    sample = raw[:65536]
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        delim = dialect.delimiter
    except Exception:
        delim = ","
    rows = list(csv.reader(raw.splitlines(), delimiter=delim))
    header = rows[0] if rows else []
    body = rows[1:] if len(rows) > 1 else []
    ncols = max([len(header), *[len(r) for r in body[:1000]]], default=0)
    # Column uniqueness/missingness and tiny preview help identify the mutation key/value column.
    col_stats = []
    for j, name in enumerate(header):
        vals = [r[j].strip() for r in body if len(r) > j and r[j].strip()]
        col_stats.append(
            {
                "index": j,
                "name": name,
                "nonempty": len(vals),
                "unique": len(set(vals)),
                "examples": vals[:5],
            }
        )
    return {
        "path": str(path),
        "size_bytes": path.stat().st_size,
        "sha256": sha256(path),
        "delimiter": delim,
        "rows_excluding_header": len(body),
        "n_columns_observed": ncols,
        "header": header,
        "column_stats": col_stats,
        "preview": body[:3],
    }


def candidate_key_columns(csv_info: dict) -> list[int]:
    out = []
    n = csv_info["rows_excluding_header"]
    for stat in csv_info["column_stats"]:
        name = str(stat["name"]).lower()
        u = stat["unique"]
        nonempty = stat["nonempty"]
        if any(tok in name for tok in ("variant", "mutation", "mutant", "sequence", "seq")):
            out.append(int(stat["index"]))
        elif n and nonempty >= 0.9 * n and u >= 0.8 * n:
            out.append(int(stat["index"]))
    return sorted(set(out))


def column_values(path: Path, delimiter: str, col: int) -> set[str]:
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as f:
        rows = csv.reader(f, delimiter=delimiter)
        next(rows, None)
        return {r[col].strip() for r in rows if len(r) > col and r[col].strip()}


def main() -> None:
    out_path = Path("results/v40_envz_dataset_audit_20261010/audit.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="envz_v40_") as tmp:
        tmpdir = Path(tmp)
        url, tar_path = download_oa_package(tmpdir)
        extract_root = tmpdir / "extract"
        extract_root.mkdir()
        with tarfile.open(tar_path, "r:gz") as tf:
            safe_extract(tf, extract_root)

        mapping, nxml = parse_nxml_mapping(extract_root)
        all_csv = sorted(extract_root.rglob("*.csv"))
        csv_infos = {p.name: sniff_csv(p) for p in all_csv}

        selected: dict[str, dict] = {}
        for label, basename in mapping.items():
            match = next((p for p in all_csv if p.name == basename), None)
            if match is not None:
                selected[label] = csv_infos[match.name]

        # If XML mapping failed, preserve every CSV; manual review can map S07/S08/S09 by filenames/headers.
        intersection_attempts = []
        if len(selected) == 3:
            paths = {
                label: next(p for p in all_csv if p.name == Path(info["path"]).name)
                for label, info in selected.items()
            }
            key_options = {label: candidate_key_columns(info) for label, info in selected.items()}
            # Try same-index candidate columns across all three datasets and record overlap sizes.
            common_indices = sorted(set.intersection(*(set(v) for v in key_options.values()))) if all(key_options.values()) else []
            for col in common_indices:
                sets = {
                    label: column_values(paths[label], selected[label]["delimiter"], col)
                    for label in TARGET_LABELS
                }
                inter = set.intersection(*(sets[label] for label in TARGET_LABELS))
                intersection_attempts.append(
                    {
                        "column_index": col,
                        "column_names": {label: selected[label]["header"][col] for label in TARGET_LABELS},
                        "unique_by_dataset": {label: len(sets[label]) for label in TARGET_LABELS},
                        "common_unique_values": len(inter),
                        "common_examples": sorted(inter)[:10],
                    }
                )
        else:
            key_options = {}

        audit = {
            "analysis": "V40 EnvZ/OmpR-RstA-CpxR dataset qualification only; no architecture score",
            "pmcid": PMCID,
            "oa_package_url": url,
            "oa_tar_sha256": sha256(tar_path),
            "nxml": nxml,
            "supplement_mapping": mapping,
            "all_csv_files": csv_infos,
            "selected_datasets": selected,
            "candidate_key_columns": key_options,
            "intersection_attempts": intersection_attempts,
            "paper_expected_single_substitutions": 1140,
            "paper_expected_regulators": ["OmpR", "RstA", "CpxR"],
            "qualification_note": "Do not freeze V40 prediction protocol until this audit is reviewed.",
        }
        out_path.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({
            "mapping": mapping,
            "csvs": {k: {"rows": v["rows_excluding_header"], "header": v["header"]} for k, v in csv_infos.items()},
            "intersections": intersection_attempts,
        }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
