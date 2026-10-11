#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import urllib.request
from collections import Counter
from pathlib import Path

import openpyxl

URL = "https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-025-62765-z/MediaObjects/41467_2025_62765_MOESM6_ESM.xlsx"
USER_AGENT = "v49-ra-sact-cyclin-schema-probe/1.0"


def download(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as response:
        return response.read()


def normalize(v):
    if v is None:
        return None
    if isinstance(v, str):
        return v.strip()
    return v


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    payload = download(URL)
    digest = hashlib.sha256(payload).hexdigest()
    tmp = Path("/tmp/v49_cyclin_supp_data4.xlsx")
    tmp.write_bytes(payload)
    wb = openpyxl.load_workbook(tmp, read_only=True, data_only=True)

    report = {
        "source_url": URL,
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
            first.append([normalize(x) for x in row[:20]])
        sheet_info = {
            "title": ws.title,
            "max_row": ws.max_row,
            "max_column": ws.max_column,
            "first_rows": first,
        }
        report["sheets"].append(sheet_info)

        # Outcome access is now allowed by preregistration. Scan for exact SCAPER label
        # only to identify table/schema, not to select a mutable background or target.
        for row_idx, row in enumerate(ws.iter_rows(values_only=True), start=1):
            vals = [normalize(x) for x in row]
            matches = [i for i, x in enumerate(vals) if isinstance(x, str) and x.upper() == "SCAPER"]
            if matches:
                report["scaper_hits"].append({
                    "sheet": ws.title,
                    "row": row_idx,
                    "columns": matches,
                    "row_preview": vals[:30],
                })
                if len(report["scaper_hits"]) >= 40:
                    break

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")

    print(json.dumps({
        "sha256": digest,
        "bytes": len(payload),
        "sheet_count": len(report["sheets"]),
        "sheets": [{"title": x["title"], "max_row": x["max_row"], "max_column": x["max_column"], "first_rows": x["first_rows"][:3]} for x in report["sheets"]],
        "scaper_hits": report["scaper_hits"][:20],
    }, indent=2, default=str))


if __name__ == "__main__":
    main()
