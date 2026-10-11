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
USER_AGENT = "v49-ra-sact-cyclin-schema-probe/1.5"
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


def list_xml(url: str) -> tuple[ET.Element, dict]:
    payload, final_url, content_type = request_bytes(url)
    return ET.fromstring(payload), {
        "url": url,
        "final_url": final_url,
        "content_type": content_type,
        "sha256": hashlib.sha256(payload).hexdigest(),
    }


def list_article_versions() -> tuple[list[str], dict]:
    query = urllib.parse.urlencode({"list-type": "2", "prefix": f"{PMCID}.", "delimiter": "/"})
    root, meta = list_xml(f"{BUCKET}/?{query}")
    prefixes = []
    for node in root.iter():
        if node.tag.rsplit("}", 1)[-1] == "Prefix" and node.text and node.text.startswith(f"{PMCID}."):
            prefixes.append(node.text.rstrip("/"))
    prefixes = sorted(set(prefixes))
    if not prefixes:
        raise RuntimeError(f"no PMC AWS article-version prefix found for {PMCID}")
    return prefixes, meta


def list_article_keys(prefix: str) -> tuple[list[str], dict]:
    query = urllib.parse.urlencode({"list-type": "2", "prefix": prefix + "/"})
    root, meta = list_xml(f"{BUCKET}/?{query}")
    keys = []
    for node in root.iter():
        if node.tag.rsplit("}", 1)[-1] == "Key" and node.text:
            keys.append(node.text)
    keys = sorted(set(keys))
    if not keys:
        raise RuntimeError(f"no objects found under PMC prefix {prefix}")
    return keys, meta


def choose_article_version(prefixes: list[str]) -> str:
    # Version selection is transport/provenance only. Prefer the unique listed version;
    # if NCBI exposes multiple versions, use the highest numeric suffix deterministically.
    def version_key(prefix: str):
        tail = prefix.rsplit(".", 1)[-1]
        try:
            return (int(tail), prefix)
        except ValueError:
            return (-1, prefix)
    return sorted(prefixes, key=version_key)[-1]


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


def object_url(key: str) -> str:
    return f"{BUCKET}/{urllib.parse.quote(key, safe='/._-')}"


def resolve_supp_data4(prefix: str, keys: list[str]) -> tuple[bytes, dict]:
    xml_keys = [k for k in keys if k.lower().endswith((".xml", ".nxml"))]
    if not xml_keys:
        raise RuntimeError(f"no XML article object found under {prefix}; keys={keys}")

    inspected = []
    all_mappings = []
    exact_hits = []
    for xml_key in xml_keys:
        xml_payload, xml_final, xml_ct = request_bytes(object_url(xml_key))
        mappings = supplementary_mappings(xml_payload)
        inspected.append({
            "key": xml_key,
            "final_url": xml_final,
            "content_type": xml_ct,
            "sha256": hashlib.sha256(xml_payload).hexdigest(),
            "mappings": mappings,
        })
        for mapping in mappings:
            row = {"xml_key": xml_key, **mapping}
            all_mappings.append(row)
            if re.search(r"\bSupplementary\s+Data\s*4\b", mapping["label_text"], re.I):
                exact_hits.append(row)

    if len(exact_hits) != 1:
        raise RuntimeError(f"expected one JATS Supplementary Data 4 mapping; hits={exact_hits}; mappings={all_mappings}")

    hit = exact_hits[0]
    href = str(hit["href"]).split("#", 1)[0]
    basename = Path(href).name
    workbook_keys = [k for k in keys if Path(k).name == basename]
    if len(workbook_keys) != 1:
        raise RuntimeError(f"Supplementary Data 4 href {href!r} did not resolve uniquely in prefix keys: {workbook_keys}")
    workbook_key = workbook_keys[0]
    payload, final_url, content_type = request_bytes(object_url(workbook_key))
    if not payload.startswith(b"PK"):
        preview = payload[:200].decode("utf-8", errors="replace")
        raise RuntimeError(
            f"mapped Supplementary Data 4 is not XLSX: key={workbook_key}; content_type={content_type}; preview={preview!r}"
        )
    return payload, {
        "article_xml_objects": inspected,
        "all_supplementary_mappings": all_mappings,
        "jats_mapping": hit,
        "selected_workbook_key": workbook_key,
        "selected_workbook_name": Path(workbook_key).name,
        "selected_workbook_url": object_url(workbook_key),
        "selected_workbook_final_url": final_url,
        "selected_workbook_content_type": content_type,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    prefixes, version_list_meta = list_article_versions()
    prefix = choose_article_version(prefixes)
    keys, key_list_meta = list_article_keys(prefix)
    payload, source_meta = resolve_supp_data4(prefix, keys)

    digest = hashlib.sha256(payload).hexdigest()
    tmp = Path("/tmp/v49_cyclin_supp_data4.xlsx")
    tmp.write_bytes(payload)
    wb = openpyxl.load_workbook(tmp, read_only=True, data_only=True)

    report = {
        "pmcid": PMCID,
        "bucket": BUCKET,
        "article_prefixes": prefixes,
        "article_prefix": prefix,
        "version_listing": version_list_meta,
        "object_listing": key_list_meta,
        "article_object_keys": keys,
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
        "article_prefixes": prefixes,
        "article_prefix": prefix,
        "selected_workbook_name": source_meta["selected_workbook_name"],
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
