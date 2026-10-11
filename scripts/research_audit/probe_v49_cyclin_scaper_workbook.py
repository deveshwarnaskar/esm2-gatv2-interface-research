#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import io
import json
import re
import tarfile
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import openpyxl

PMCID = "PMC12356897"
OA_API = f"https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={PMCID}"
USER_AGENT = "v49-ra-sact-cyclin-schema-probe/1.2"
XLINK = "{http://www.w3.org/1999/xlink}href"


def request_bytes(url: str) -> tuple[bytes, str, str]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=180) as response:
        return response.read(), response.geturl(), response.headers.get("Content-Type", "")


def normalize(v):
    if v is None:
        return None
    if isinstance(v, str):
        return v.strip()
    return v


def oa_package_url() -> tuple[str, dict]:
    payload, final_url, content_type = request_bytes(OA_API)
    root = ET.fromstring(payload)
    links = []
    for node in root.iter("link"):
        links.append({"format": node.attrib.get("format"), "href": node.attrib.get("href")})
    tgz = [x for x in links if x.get("format") == "tgz" and x.get("href")]
    if len(tgz) != 1:
        raise RuntimeError(f"expected one PMC OA tgz link, got {links}")
    href = str(tgz[0]["href"])
    if href.startswith("ftp://ftp.ncbi.nlm.nih.gov/"):
        href = "https://ftp.ncbi.nlm.nih.gov/" + href[len("ftp://ftp.ncbi.nlm.nih.gov/"):]
    return href, {
        "oa_api": OA_API,
        "oa_api_final_url": final_url,
        "oa_api_content_type": content_type,
        "oa_api_sha256": hashlib.sha256(payload).hexdigest(),
        "links": links,
    }


def locate_supp_data4(members: dict[str, bytes]) -> tuple[str, dict]:
    xml_names = [name for name in members if name.lower().endswith((".xml", ".nxml"))]
    mappings = []
    for name in xml_names:
        try:
            root = ET.fromstring(members[name])
        except ET.ParseError:
            continue
        for supp in root.iter():
            tag = supp.tag.rsplit("}", 1)[-1]
            if tag != "supplementary-material":
                continue
            text = " ".join(" ".join(supp.itertext()).split())
            href = supp.attrib.get(XLINK) or supp.attrib.get("href")
            if not href:
                for child in supp.iter():
                    href = child.attrib.get(XLINK) or child.attrib.get("href")
                    if href:
                        break
            if href:
                mappings.append({"label_text": text[:240], "href": href, "xml": name})
    exact = [m for m in mappings if re.search(r"\bSupplementary\s+Data\s*4\b", m["label_text"], re.I)]
    if len(exact) != 1:
        raise RuntimeError(f"expected one JATS mapping for Supplementary Data 4; mappings={mappings}")
    href = exact[0]["href"].split("#", 1)[0]
    candidates = [name for name in members if name == href or name.endswith("/" + href) or Path(name).name == Path(href).name]
    if len(candidates) != 1:
        raise RuntimeError(f"Supplementary Data 4 href {href!r} did not resolve uniquely: {candidates}")
    return candidates[0], {"jats_mapping": exact[0], "all_supplementary_mappings": mappings}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    package_url, oa_meta = oa_package_url()
    tgz, package_final_url, package_ct = request_bytes(package_url)
    package_sha = hashlib.sha256(tgz).hexdigest()
    members: dict[str, bytes] = {}
    with tarfile.open(fileobj=io.BytesIO(tgz), mode="r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            fh = tf.extractfile(member)
            if fh is None:
                continue
            members[member.name] = fh.read()

    workbook_name, mapping_meta = locate_supp_data4(members)
    payload = members[workbook_name]
    if not payload.startswith(b"PK"):
        raise RuntimeError(f"resolved Supplementary Data 4 is not XLSX ZIP: {workbook_name}")

    digest = hashlib.sha256(payload).hexdigest()
    tmp = Path("/tmp/v49_cyclin_supp_data4.xlsx")
    tmp.write_bytes(payload)
    wb = openpyxl.load_workbook(tmp, read_only=True, data_only=True)

    report = {
        "pmcid": PMCID,
        **oa_meta,
        "oa_package_url": package_url,
        "oa_package_final_url": package_final_url,
        "oa_package_content_type": package_ct,
        "oa_package_sha256": package_sha,
        "oa_package_bytes": len(tgz),
        "oa_package_member_count": len(members),
        "oa_package_member_names": sorted(members),
        "supplementary_mapping": mapping_meta,
        "selected_workbook_name": workbook_name,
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
        report["sheets"].append({
            "title": ws.title,
            "max_row": ws.max_row,
            "max_column": ws.max_column,
            "first_rows": first,
        })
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
        "pmcid": PMCID,
        "oa_package_sha256": package_sha,
        "selected_workbook_name": workbook_name,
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
