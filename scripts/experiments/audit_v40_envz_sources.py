#!/usr/bin/env python3
from __future__ import annotations

import csv
import hashlib
import json
import re
import tempfile
import zipfile
from pathlib import Path

import requests

PMCID = "PMC10160972"
SUPP_URL = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{PMCID}/supplementaryFiles"
TARGET_LABELS = ("Dataset S07", "Dataset S08", "Dataset S09")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def safe_extract_zip(zf: zipfile.ZipFile, dest: Path) -> None:
    root = dest.resolve()
    for info in zf.infolist():
        target = (dest / info.filename).resolve()
        if root not in target.parents and target != root:
            raise RuntimeError(f"unsafe archive member {info.filename}")
    zf.extractall(dest)


def download_supplements(dest: Path) -> Path:
    r = requests.get(SUPP_URL, timeout=180)
    r.raise_for_status()
    archive = dest / "supplementaryFiles.zip"
    archive.write_bytes(r.content)
    if not zipfile.is_zipfile(archive):
        preview = r.content[:200].decode("utf-8", errors="replace")
        raise RuntimeError(f"Europe PMC response is not ZIP: {preview!r}")
    return archive


def sniff_csv(path: Path) -> dict:
    raw = path.read_text(encoding="utf-8-sig", errors="replace")
    try:
        delim = csv.Sniffer().sniff(raw[:65536], delimiters=",\t;").delimiter
    except Exception:
        delim = ","
    rows = list(csv.reader(raw.splitlines(), delimiter=delim))
    header = rows[0] if rows else []
    body = rows[1:] if len(rows) > 1 else []
    stats = []
    for j, name in enumerate(header):
        vals = [r[j].strip() for r in body if len(r) > j and r[j].strip()]
        stats.append({
            "index": j,
            "name": name,
            "nonempty": len(vals),
            "unique": len(set(vals)),
            "examples": vals[:5],
        })
    return {
        "path": str(path),
        "basename": path.name,
        "size_bytes": path.stat().st_size,
        "sha256": sha256(path),
        "delimiter": delim,
        "rows_excluding_header": len(body),
        "header": header,
        "column_stats": stats,
        "preview": body[:3],
    }


def supplement_number(name: str) -> int | None:
    low = name.lower()
    for pat in (r"(?:sapp|supp|dataset[_ -]?s?)(\d+)", r"[_-]s(\d+)(?:[_\.-]|$)"):
        m = re.search(pat, low)
        if m:
            return int(m.group(1))
    return None


def map_target_csvs(all_csv: list[Path]) -> dict[str, Path]:
    by_num = {}
    for p in all_csv:
        n = supplement_number(p.name)
        if n is not None:
            by_num[n] = p
    mapped = {}
    for n, label in zip((7, 8, 9), TARGET_LABELS):
        if n in by_num:
            mapped[label] = by_num[n]
    if len(mapped) == 3:
        return mapped
    # The paper has exactly three CSV supplementary datasets, S07-S09.
    if len(all_csv) == 3:
        ordered = sorted(all_csv, key=lambda p: (supplement_number(p.name) or 9999, p.name))
        return {label: p for label, p in zip(TARGET_LABELS, ordered)}
    return mapped


def candidate_key_columns(info: dict) -> list[int]:
    n = info["rows_excluding_header"]
    out = []
    for stat in info["column_stats"]:
        name = str(stat["name"]).lower()
        if any(x in name for x in ("variant", "mutation", "mutant", "sequence", "seq")):
            out.append(int(stat["index"]))
        elif n and stat["nonempty"] >= 0.9 * n and stat["unique"] >= 0.8 * n:
            out.append(int(stat["index"]))
    return sorted(set(out))


def values(path: Path, delimiter: str, col: int) -> set[str]:
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as f:
        r = csv.reader(f, delimiter=delimiter)
        next(r, None)
        return {row[col].strip() for row in r if len(row) > col and row[col].strip()}


def main() -> None:
    output = Path("results/v40_envz_dataset_audit_20261010/audit.json")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="v40_envz_") as td:
        temp = Path(td)
        archive = download_supplements(temp)
        extract = temp / "extract"
        extract.mkdir()
        with zipfile.ZipFile(archive) as zf:
            safe_extract_zip(zf, extract)

        all_files = sorted(p for p in extract.rglob("*") if p.is_file())
        all_csv = sorted(p for p in all_files if p.suffix.lower() == ".csv")
        infos = {p.name: sniff_csv(p) for p in all_csv}
        mapping_paths = map_target_csvs(all_csv)
        selected = {label: infos[p.name] for label, p in mapping_paths.items()}
        key_options = {label: candidate_key_columns(info) for label, info in selected.items()}

        intersection_attempts = []
        if len(selected) == 3 and all(key_options.get(label) for label in TARGET_LABELS):
            common_cols = sorted(set.intersection(*(set(key_options[label]) for label in TARGET_LABELS)))
            for col in common_cols:
                sets = {
                    label: values(mapping_paths[label], selected[label]["delimiter"], col)
                    for label in TARGET_LABELS
                }
                common = set.intersection(*(sets[label] for label in TARGET_LABELS))
                intersection_attempts.append({
                    "column_index": col,
                    "column_names": {label: selected[label]["header"][col] for label in TARGET_LABELS},
                    "unique_by_dataset": {label: len(sets[label]) for label in TARGET_LABELS},
                    "common_unique_values": len(common),
                    "common_examples": sorted(common)[:10],
                })

        audit = {
            "analysis": "V40 EnvZ/OmpR-RstA-CpxR dataset qualification only; no architecture score",
            "pmcid": PMCID,
            "supplementary_url": SUPP_URL,
            "supplement_zip_sha256": sha256(archive),
            "archive_files": [str(p.relative_to(extract)) for p in all_files],
            "csv_count": len(all_csv),
            "all_csv_files": infos,
            "supplement_mapping": {k: v.name for k, v in mapping_paths.items()},
            "selected_datasets": selected,
            "candidate_key_columns": key_options,
            "intersection_attempts": intersection_attempts,
            "paper_expected_single_substitutions": 1140,
            "paper_expected_regulators": ["OmpR", "RstA", "CpxR"],
            "qualification_note": "Do not freeze a V40 prediction protocol until this audit is reviewed.",
        }
        output.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({
            "csv_count": len(all_csv),
            "mapping": audit["supplement_mapping"],
            "csvs": {k: {"rows": v["rows_excluding_header"], "header": v["header"]} for k, v in infos.items()},
            "intersections": intersection_attempts,
        }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
