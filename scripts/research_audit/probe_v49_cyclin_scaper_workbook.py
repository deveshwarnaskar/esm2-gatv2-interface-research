#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import openpyxl

PMCID = "PMC12356897"
BUCKET = "https://pmc-oa-opendata.s3.amazonaws.com"
USER_AGENT = "v49-ra-sact-cyclin-schema-probe/1.3"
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


def list_article_versions() -> tuple[list[str], dict]:
    query = urllib.parse.urlencode({"list-type": "2", "prefix": f"{PMCID}.", "delimiter": "/"})
    url = f"{BUCKET}/?{query}"
    payload, final_url, content_type = request_bytes(url)
    root = ET.fromstring(payload)
    prefixes = []
    for node in root.iter():
        if node.tag.rsplit("}", 1)[-1] == "Prefix" and node.text and node.text.startswith(f"{PMCID}."):
            prefixes.append(node.text.rstrip("/"))
    prefixes = sorted(set(prefixes))
    if not prefixes:
        raise RuntimeError(f"no PMC AWS article-version prefix found for {PMCID}")
    return prefixes, {
        "list_url": url,
        "list_final_url": final_url,
        "list_content_type": content_type,
        "list_sha256": hashlib.sha256(payload).hexdigest(),
    }


def s3_url_from_metadata(value: str) -> str:
    value = str(value).split("?", 1)[0]
    prefix = "s3://pmc-oa-opendata/"
    if not value.startswith(prefix):
        raise RuntimeError(f"unexpected PMC S3 URL: {value}")
    key = value[len(prefix):]
    return f"{BUCKET}/{urllib.parse.quote(key, safe='/._-')}"


def select_article_version(prefixes: list[str]) -> tuple[str, dict, dict]:
    candidates = []
    for prefix in prefixes:
        meta_url = f"{BUCKET}/{prefix}/{prefix}.json"
        payload, final_url, content_type = request_bytes(meta_url)
        meta = json.loads(payload.decode("utf-8"))
        candidates.append({
            "prefix": prefix,
            "metadata": meta,
            "metadata_url": meta_url,
            "metadata_final_url": final_url,
            "metadata_content_type": content_type,
            "metadata_sha256": hashlib.sha256(payload).hexdigest(),
        })
    published = [c for c in candidates if str(c["metadata"].get("is_manuscript", "")).lower() not in {"yes", "true", "1"}]
    if len(published) == 1:
        chosen = published[0]
    elif len(candidates) == 1:
        chosen = candidates[0]
    else:
        doi_hits = [c for c in published if str(c["metadata"].get("doi", "")).lower() == "10.1038/s41467-025-62765-z"]
        if len(doi_hits) != 1:
            raise RuntimeError(f"could not choose unique published PMC version: {[c['prefix'] for c in candidates]}")
        chosen = doi_hits[0]
    return chosen["prefix"], chosen["metadata"], {"all_versions": candidates, "selected": chosen}


def supplementary_mappings(xml_payload: bytes) -> list[dict]:
    root = ET.fromstring(xml_payload)
    mappings = []
    for supp in root.iter():
        if supp.tag.rsplit("}", 1)[-1] != "supplementary-material":
            continue
        text = " ".join(" ".join(supp.itertext()).split())
        href = supp.attrib.get(XLINK) or supp.attrib.get("href")
        if not href:
            for child in supp.iter():
                href = child.attrib.get(XLINK) or child.attrib.get("href")
                if href:
                    break
        if href:
            mappings.append({"label_text": text[:300], "href": href})
    return mappings


def resolve_supp_data4(prefix: str, metadata: dict) -> tuple[bytes, dict]:
    xml_url = metadata.get("xml_url")
    if not xml_url:
        xml_url = f"s3://pmc-oa-opendata/{prefix}/{prefix}.xml"
    xml_https = s3_url_from_metadata(xml_url)
    xml_payload, xml_final, xml_ct = request_bytes(xml_https)
    mappings = supplementary_mappings(xml_payload)
    exact = [m for m in mappings if re.search(r"\bSupplementary\s+Data\s*4\b", m["label_text"], re.I)]
    if len(exact) != 1:
        raise RuntimeError(f"expected one JATS Supplementary Data 4 mapping; mappings={mappings}")
    href = exact[0]["href"].split("#", 1)[0]
    filename = Path(href).name
    workbook_url = f"{BUCKET}/{prefix}/{urllib.parse.quote(filename, safe='._-')}"
    payload, final_url, content_type = request_bytes(workbook_url)
    if not payload.startswith(b"PK"):
        preview = payload[:200].decode("utf-8", errors="replace")
        raise RuntimeError(f"mapped Supplementary Data 4 is not XLSX: {filename}; content_type={content_type}; preview={preview!r}")
    return payload, {
        "xml_url": xml_https,
        "xml_final_url": xml_final,
        "xml_content_type": xml_ct,
        "xml_sha256": hashlib.sha256(xml_payload).hexdigest(),
        "all_supplementary_mappings": mappings,
        "jats_mapping": exact[0],
        "selected_workbook_name": filename,
        "selected_workbook_url": workbook_url,
        "selected_workbook_final_url": final_url,
        "selected_workbook_content_type": content_type,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    prefixes, list_meta = list_article_versions()
    prefix, metadata, version_meta = select_article_version(prefixes)
    payload, source_meta = resolve_supp_data4(prefix, metadata)
    digest = hashlib.sha256(payload).hexdigest()
    tmp = Path("/tmp/v49_cyclin_supp_data4.xlsx")
    tmp.write_bytes(payload)
    wb = openpyxl.load_workbook(tmp, read_only=True, data_only=True)

    report = {
        "pmcid": PMCID,
        "bucket": BUCKET,
        "article_prefix": prefix,
        "article_metadata": metadata,
        "version_resolution": version_meta,
        "bucket_listing": list_meta,
        "source": source_meta,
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
        report["sheets"].append({"title": ws.title, "max_row": ws.max_row, "max_column": ws.max_column, "first_rows": first})
        for row_idx, row in enumerate(ws.iter_rows(values_only=True), start=1):
            vals = [normalize(x) for x in row]
            matches = [i for i, x in enumerate(vals) if isinstance(x, str) and x.upper() == "SCAPER"]
            if matches:
                report["scaper_hits"].append({"sheet": ws.title, "row": row_idx, "columns": matches, "row_preview": vals[:40]})
                if len(report["scaper_hits"]) >= 60:
                    break

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2, sort_keys=True, default=str) + "\n", encoding="utf-8")
    print(json.dumps({
        "pmcid": PMCID,
        "article_prefix": prefix,
        "selected_workbook_name": source_meta["selected_workbook_name"],
        "sha256": digest,
        "bytes": len(payload),
        "sheet_count": len(report["sheets"]),
        "sheets": [{"title": x["title"], "max_row": x["max_row"], "max_column": x["max_column"], "first_rows": x["first_rows"][:3]} for x in report["sheets"]],
        "scaper_hits": report["scaper_hits"][:30],
    }, indent=2, default=str))


if __name__ == "__main__":
    main()
