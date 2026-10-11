#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
from typing import Any

import openpyxl

PARTNERS = ("CGI-58", "G0S2", "PLIN1", "PLIN5", "CIDEC")
ALIASES = {
    "CGI-58": ("CGI-58", "CGI58", "ABHD5"),
    "G0S2": ("G0S2",),
    "PLIN1": ("PLIN1", "Plin1"),
    "PLIN5": ("PLIN5", "Plin5"),
    "CIDEC": ("CIDEC", "FSP27"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm(x: Any) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "", str(x or "")).upper()


def partner_from_header(header: Any) -> str | None:
    nh = norm(header)
    for partner, aliases in ALIASES.items():
        if any(norm(a) in nh for a in aliases):
            return partner
    return None


def looks_variant_header(header: Any) -> bool:
    nh = norm(header)
    keys = ("VARIANT", "MUTATION", "MUTANT", "AACHANGE", "SUBSTITUTION", "PROTEINVARIANT")
    return any(k in nh for k in keys)


def is_finite_number(v: Any) -> bool:
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return False
    try:
        return v == v and abs(float(v)) != float("inf")
    except Exception:
        return False


def sheet_probe(ws) -> dict[str, Any]:
    # Header discovery is restricted to first 15 rows. No score magnitudes are emitted.
    header_candidates = []
    max_col = min(ws.max_column, 250)
    max_row = min(ws.max_row, 15)
    for r in range(1, max_row + 1):
        vals = [ws.cell(r, c).value for c in range(1, max_col + 1)]
        partner_cols = {}
        variant_cols = []
        for c, v in enumerate(vals, start=1):
            p = partner_from_header(v)
            if p and p not in partner_cols:
                partner_cols[p] = c
            if looks_variant_header(v):
                variant_cols.append(c)
        header_candidates.append({
            "row": r,
            "nonempty_headers": sum(v not in (None, "") for v in vals),
            "partners_detected": sorted(partner_cols),
            "partner_columns": {p: partner_cols[p] for p in sorted(partner_cols)},
            "variant_columns": variant_cols,
            "headers": [str(v)[:160] if v not in (None, "") else None for v in vals],
        })

    best = max(header_candidates, key=lambda x: (len(x["partners_detected"]), bool(x["variant_columns"]), x["nonempty_headers"]), default=None)
    result = {
        "title": ws.title,
        "max_row": int(ws.max_row),
        "max_column": int(ws.max_column),
        "header_candidates": header_candidates,
        "best_header_row": best["row"] if best else None,
        "partners_detected": best["partners_detected"] if best else [],
        "partner_columns": best["partner_columns"] if best else {},
        "variant_columns": best["variant_columns"] if best else [],
    }

    # If all five partner columns are visible in one table, count complete numeric rows only.
    # Score magnitudes are never stored or printed.
    if best and set(best["partners_detected"]) == set(PARTNERS):
        pcols = [best["partner_columns"][p] for p in PARTNERS]
        vcol = best["variant_columns"][0] if best["variant_columns"] else None
        complete = 0
        distinct_variants = set()
        per_partner_numeric = {p: 0 for p in PARTNERS}
        exact_profile_fingerprints = {p: hashlib.sha256() for p in PARTNERS}
        for r in range(best["row"] + 1, ws.max_row + 1):
            vals = [ws.cell(r, c).value for c in pcols]
            for p, v in zip(PARTNERS, vals):
                if is_finite_number(v):
                    per_partner_numeric[p] += 1
                    # Equality audit uses hashes only; values are not emitted.
                    exact_profile_fingerprints[p].update(repr(float(v)).encode("ascii"))
                    exact_profile_fingerprints[p].update(b"\n")
            if all(is_finite_number(v) for v in vals):
                complete += 1
                if vcol is not None:
                    vv = ws.cell(r, vcol).value
                    if vv not in (None, ""):
                        distinct_variants.add(str(vv).strip())
        result["complete_numeric_rows_all_five"] = complete
        result["distinct_variant_ids_complete"] = len(distinct_variants) if vcol is not None else None
        result["per_partner_numeric_counts"] = per_partner_numeric
        hashes = {p: exact_profile_fingerprints[p].hexdigest() for p in PARTNERS}
        result["partner_profile_hashes"] = hashes
        result["all_partner_profiles_distinct_exact"] = len(set(hashes.values())) == len(PARTNERS)
    return result


def probe(path: Path) -> dict[str, Any]:
    wb = openpyxl.load_workbook(path, read_only=False, data_only=True)
    return {
        "file": path.name,
        "sha256": sha256(path),
        "sheet_names": wb.sheetnames,
        "sheets": [sheet_probe(wb[s]) for s in wb.sheetnames],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--supp-data-2", required=True)
    ap.add_argument("--source-data", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    files = [probe(Path(args.supp_data_2)), probe(Path(args.source_data))]
    qualifying_tables = []
    for f in files:
        for s in f["sheets"]:
            n = s.get("distinct_variant_ids_complete")
            rows = s.get("complete_numeric_rows_all_five", 0)
            distinct = s.get("all_partner_profiles_distinct_exact", False)
            if set(s.get("partners_detected", [])) == set(PARTNERS) and max(rows, n or 0) >= 200 and distinct:
                qualifying_tables.append({
                    "file": f["file"], "sha256": f["sha256"], "sheet": s["title"],
                    "header_row": s["best_header_row"], "complete_numeric_rows": rows,
                    "distinct_variant_ids_complete": n,
                    "partner_columns": s["partner_columns"], "variant_columns": s["variant_columns"],
                })

    result = {
        "status": "ATGL_QUALIFICATION_PASS" if qualifying_tables else "ATGL_QUALIFICATION_NEEDS_SCHEMA_REVIEW",
        "outcome_blind": True,
        "partners_required": list(PARTNERS),
        "minimum_common_variants": 200,
        "files": files,
        "qualifying_tables": qualifying_tables,
        "score_magnitudes_emitted": False,
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "files": [{"file": f["file"], "sha256": f["sha256"], "sheet_names": f["sheet_names"]} for f in files],
        "qualifying_tables": qualifying_tables,
        "score_magnitudes_emitted": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
