#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from pathlib import Path

import openpyxl

DATASET_ID = "bs54ny7ns2"
DATASET_VERSION = 4
FILES_API = f"https://api.data.mendeley.com/datasets/publics/{DATASET_ID}/files?version={DATASET_VERSION}&$limit=100"
USER_AGENT = "v49-ra-sact-cyclin-schema-probe/1.1"


def request_bytes(url: str, accept: str | None = None) -> tuple[bytes, str, str]:
    headers = {"User-Agent": USER_AGENT}
    if accept:
        headers["Accept"] = accept
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req, timeout=120) as response:
        return response.read(), response.geturl(), response.headers.get("Content-Type", "")


def normalize(v):
    if v is None:
        return None
    if isinstance(v, str):
        return v.strip()
    return v


def choose_supp_data4(files) -> dict:
    if isinstance(files, dict):
        for key in ("results", "files", "data"):
            if isinstance(files.get(key), list):
                files = files[key]
                break
    if not isinstance(files, list):
        raise RuntimeError(f"unexpected Mendeley files payload type: {type(files).__name__}")
    matches = []
    for f in files:
        if not isinstance(f, dict):
            continue
        name = str(f.get("filename") or f.get("name") or "").strip()
        low = name.lower().replace("_", " ").replace("-", " ")
        if "supplementary" in low and "data" in low and "4" in low and name.lower().endswith((".xlsx", ".xls")):
            matches.append(f)
    if len(matches) != 1:
        names = [str(f.get("filename") or f.get("name") or "") for f in files if isinstance(f, dict)]
        raise RuntimeError(f"expected exactly one Supplementary Data 4 workbook, found {len(matches)}; files={names}")
    return matches[0]


def file_download_url(file_meta: dict) -> str:
    details = file_meta.get("content_details") or {}
    direct = details.get("download_url") or file_meta.get("download_url")
    if direct:
        return str(direct)
    file_id = file_meta.get("id")
    if not file_id:
        raise RuntimeError("selected Mendeley file has no id or download_url")
    return f"https://api.data.mendeley.com/datasets/{DATASET_ID}/files/{file_id}/file_downloaded?version={DATASET_VERSION}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    files_payload, files_final_url, files_ct = request_bytes(
        FILES_API, "application/json, application/vnd.mendeley-public-dataset.1+json"
    )
    files = json.loads(files_payload.decode("utf-8"))
    selected = choose_supp_data4(files)
    download_url = file_download_url(selected)
    payload, final_url, content_type = request_bytes(download_url)
    if not payload.startswith(b"PK"):
        preview = payload[:300].decode("utf-8", errors="replace")
        raise RuntimeError(
            f"Mendeley selected file was not XLSX ZIP: content_type={content_type!r} final_url={final_url!r} preview={preview!r}"
        )

    digest = hashlib.sha256(payload).hexdigest()
    tmp = Path("/tmp/v49_cyclin_supp_data4.xlsx")
    tmp.write_bytes(payload)
    wb = openpyxl.load_workbook(tmp, read_only=True, data_only=True)

    report = {
        "dataset_id": DATASET_ID,
        "dataset_version": DATASET_VERSION,
        "files_api": FILES_API,
        "files_api_final_url": files_final_url,
        "files_api_content_type": files_ct,
        "selected_file_metadata": selected,
        "selected_download_final_url": final_url,
        "selected_download_content_type": content_type,
        "sha256": digest,
        "bytes": len(payload),
        "sheets": [],
        "scaper_hits": [],
    }

    for ws in wb.worksheets:
        rows = ws.iter_rows(values_only=True)
        first = []
        for _ in range(8):
            try:
                row = next(rows)
            except StopIteration:
                break
            first.append([normalize(x) for x in row[:24]])
        sheet_info = {
            "title": ws.title,
            "max_row": ws.max_row,
            "max_column": ws.max_column,
            "first_rows": first,
        }
        report["sheets"].append(sheet_info)

        for row_idx, row in enumerate(ws.iter_rows(values_only=True), start=1):
            vals = [normalize(x) for x in row]
            matches = [i for i, x in enumerate(vals) if isinstance(x, str) and x.upper() == "SCAPER"]
            if matches:
                report["scaper_hits"].append({
                    "sheet": ws.title,
                    "row": row_idx,
                    "columns": matches,
                    "row_preview": vals[:40],
                })
                if len(report["scaper_hits"]) >= 60:
                    break

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")

    print(json.dumps({
        "dataset_id": DATASET_ID,
        "dataset_version": DATASET_VERSION,
        "selected_file": str(selected.get("filename") or selected.get("name")),
        "selected_file_id": selected.get("id"),
        "sha256": digest,
        "bytes": len(payload),
        "sheet_count": len(report["sheets"]),
        "sheets": [
            {"title": x["title"], "max_row": x["max_row"], "max_column": x["max_column"], "first_rows": x["first_rows"][:3]}
            for x in report["sheets"]
        ],
        "scaper_hits": report["scaper_hits"][:30],
    }, indent=2, default=str))


if __name__ == "__main__":
    main()
