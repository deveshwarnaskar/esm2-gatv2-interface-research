#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import tempfile
import zipfile
from collections import Counter
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent
V40_PATH = HERE / "audit_v40_envz_sources.py"
spec = importlib.util.spec_from_file_location("v40_envz", V40_PATH)
v40 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v40)

AUTHOR_REPO = "d-ghose/laub"
AUTHOR_COMMIT = "a78399cb50b44e9432c05757392d110845b579aa"
MAP_URL = (
    "https://raw.githubusercontent.com/d-ghose/laub/"
    f"{AUTHOR_COMMIT}/index_variant_pairs.csv"
)
CANONICAL_AA = set("ACDEFGHIKLMNPQRSTVWY")
TARGET_LABELS = v40.TARGET_LABELS
EXPECTED_TOTAL = 1201
EXPECTED_MISSENSE = 1140
EXPECTED_STOP = 60
EXPECTED_WT = 1
EXPECTED_LENGTH = 60


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def infer_wt(sequences: list[str]) -> str:
    if not sequences:
        raise ValueError("empty sequence library")
    lengths = {len(s) for s in sequences}
    if len(lengths) != 1:
        raise ValueError(f"mixed sequence lengths: {sorted(lengths)}")
    length = next(iter(lengths))
    wt = []
    for pos in range(length):
        counts = Counter(s[pos] for s in sequences if s[pos] in CANONICAL_AA)
        if not counts:
            raise ValueError(f"no canonical residues at position {pos + 1}")
        top = counts.most_common()
        if len(top) > 1 and top[0][1] == top[1][1]:
            raise ValueError(f"ambiguous modal residue at position {pos + 1}")
        wt.append(top[0][0])
    return "".join(wt)


def classify_variant(wt: str, variant: str) -> dict:
    if len(variant) != len(wt):
        return {"class": "INVALID", "reason": "length_mismatch"}
    diffs = [i for i, (a, b) in enumerate(zip(wt, variant)) if a != b]
    if not diffs:
        return {"class": "WT", "mutation_key": "WT"}
    if len(diffs) != 1:
        return {"class": "INVALID", "reason": f"hamming_{len(diffs)}"}
    pos = diffs[0]
    mutant = variant[pos]
    if mutant == "*":
        return {
            "class": "STOP",
            "position_local_1based": pos + 1,
            "wt": wt[pos],
            "mutant": mutant,
            "mutation_key": f"{wt[pos]}{pos + 1}*",
        }
    if mutant in CANONICAL_AA and mutant != wt[pos]:
        return {
            "class": "MISSENSE",
            "position_local_1based": pos + 1,
            "wt": wt[pos],
            "mutant": mutant,
            "mutation_key": f"{wt[pos]}{pos + 1}{mutant}",
        }
    return {"class": "INVALID", "reason": f"noncanonical_mutant_{mutant!r}"}


def parse_mapping(raw: bytes) -> tuple[dict[int, str], str, dict[int, dict]]:
    """Parse the pinned author map, which is headerless at the frozen commit.

    A two-column optional-header form is also accepted for a synthetic regression test,
    but physical records are always parsed as explicit integer index + sequence pairs.
    """
    rows = list(csv.reader(raw.decode("utf-8-sig").splitlines()))
    if not rows:
        raise ValueError("empty mapping file")
    start = 0
    if len(rows[0]) >= 2 and rows[0][0].strip().lower() == "index" and rows[0][1].strip().lower() == "variant":
        start = 1
    mapping: dict[int, str] = {}
    for row_number, row in enumerate(rows[start:], start=start + 1):
        if len(row) != 2:
            raise ValueError(f"mapping row {row_number} does not have exactly two fields: {row}")
        try:
            idx = int(row[0].strip())
        except ValueError as exc:
            raise ValueError(f"mapping row {row_number} has non-integer index {row[0]!r}") from exc
        seq = row[1].strip()
        if not seq:
            raise ValueError(f"mapping row {row_number} has empty sequence")
        if idx in mapping:
            raise ValueError(f"duplicate mapping index {idx}")
        mapping[idx] = seq
    wt = infer_wt(list(mapping.values()))
    classes = {idx: classify_variant(wt, seq) for idx, seq in mapping.items()}
    return mapping, wt, classes


def find_index_column(fieldnames: list[str] | None) -> str:
    if not fieldnames:
        raise ValueError("assay CSV has no header")
    exact = [name for name in fieldnames if name.strip().lower() == "index"]
    if len(exact) != 1:
        raise ValueError(f"expected one explicit index column, got {fieldnames}")
    return exact[0]


def read_assay_indices(path: Path) -> tuple[list[int], dict]:
    raw = path.read_bytes()
    text = raw.decode("utf-8-sig", errors="strict")
    reader = csv.DictReader(text.splitlines())
    key = find_index_column(reader.fieldnames)
    values: list[int] = []
    for row in reader:
        cell = str(row.get(key, "")).strip()
        if not cell:
            continue
        x = float(cell)
        if not x.is_integer():
            raise ValueError(f"non-integer assay index {cell!r} in {path.name}")
        values.append(int(x))
    return values, {
        "filename": path.name,
        "sha256": sha256_bytes(raw),
        "rows_with_index": len(values),
        "unique_indices": len(set(values)),
        "duplicate_indices": sorted(k for k, n in Counter(values).items() if n > 1),
    }


def geometry_summary(classes: dict[int, dict]) -> dict:
    counts = Counter(rec["class"] for rec in classes.values())
    return {
        "total": len(classes),
        "WT": counts.get("WT", 0),
        "MISSENSE": counts.get("MISSENSE", 0),
        "STOP": counts.get("STOP", 0),
        "INVALID": counts.get("INVALID", 0),
    }


def qualify(mapping: dict[int, str], wt: str, classes: dict[int, dict], assay_sets: dict[str, set[int]], assay_meta: dict[str, dict]) -> dict:
    geom = geometry_summary(classes)
    missense_all = {idx for idx, rec in classes.items() if rec["class"] == "MISSENSE"}
    stop_all = {idx for idx, rec in classes.items() if rec["class"] == "STOP"}
    wt_all = {idx for idx, rec in classes.items() if rec["class"] == "WT"}
    invalid_all = {idx for idx, rec in classes.items() if rec["class"] == "INVALID"}

    per_assay = {}
    all_mapping_indices = set(mapping)
    for label in TARGET_LABELS:
        observed = assay_sets[label]
        unknown = observed - all_mapping_indices
        missing_missense = missense_all - observed
        missing_stop = stop_all - observed
        missing_wt = wt_all - observed
        per_assay[label] = {
            **assay_meta[label],
            "unknown_indices": sorted(unknown),
            "present_missense": len(missense_all & observed),
            "present_stop": len(stop_all & observed),
            "present_wt": len(wt_all & observed),
            "missing_missense_count": len(missing_missense),
            "missing_missense_indices": sorted(missing_missense),
            "missing_missense_keys": sorted(classes[i]["mutation_key"] for i in missing_missense),
            "missing_stop_count": len(missing_stop),
            "missing_stop_indices": sorted(missing_stop),
            "missing_stop_keys": sorted(classes[i]["mutation_key"] for i in missing_stop),
            "missing_wt_count": len(missing_wt),
            "missing_wt_indices": sorted(missing_wt),
        }

    shared_missense = set.intersection(*(missense_all & assay_sets[label] for label in TARGET_LABELS))
    mapping_geometry_ok = (
        geom == {
            "total": EXPECTED_TOTAL,
            "WT": EXPECTED_WT,
            "MISSENSE": EXPECTED_MISSENSE,
            "STOP": EXPECTED_STOP,
            "INVALID": 0,
        }
        and len(wt) == EXPECTED_LENGTH
    )
    assay_integrity_ok = all(
        not per_assay[label]["duplicate_indices"] and not per_assay[label]["unknown_indices"]
        for label in TARGET_LABELS
    )
    full_missense_ok = len(shared_missense) == EXPECTED_MISSENSE and all(
        per_assay[label]["missing_missense_count"] == 0 for label in TARGET_LABELS
    )
    passed = mapping_geometry_ok and assay_integrity_ok and full_missense_ok

    return {
        "analysis": "V43 EnvZ mutation-identity mapping qualification only; no architecture score",
        "decision": "V43_ENVZ_MAPPING_PASS_FULL_1140" if passed else "V43_ENVZ_MAPPING_FAIL_FULL_1140",
        "mapping_geometry_ok": mapping_geometry_ok,
        "assay_integrity_ok": assay_integrity_ok,
        "full_1140_shared_missense_ok": full_missense_ok,
        "wt_sequence_60aa": wt,
        "wt_mapping_indices": sorted(wt_all),
        "mapping_geometry": geom,
        "invalid_mapping_indices": sorted(invalid_all),
        "per_assay": per_assay,
        "shared_missense_count": len(shared_missense),
        "shared_missense_indices": sorted(shared_missense),
        "shared_missense_keys": sorted(classes[i]["mutation_key"] for i in shared_missense),
        "qualification_note": (
            "A PASS qualifies the mapped EnvZ assay family for a later separately frozen prediction experiment; "
            "it does not establish architecture performance or novelty."
        ),
        "protected_final_holdout_sealed": True,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="results/v43_envz_mapping_qualification_20261010/qualification.json")
    args = ap.parse_args()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="v43_envz_") as td:
        temp = Path(td)
        session = requests.Session()
        map_response = session.get(MAP_URL, timeout=120)
        map_response.raise_for_status()
        map_raw = map_response.content
        mapping, wt, classes = parse_mapping(map_raw)

        archive = v40.download_supplements(temp)
        extract = temp / "extract"
        extract.mkdir()
        with zipfile.ZipFile(archive) as zf:
            v40.safe_extract_zip(zf, extract)
        all_csv = sorted(p for p in extract.rglob("*") if p.is_file() and p.suffix.lower() == ".csv")
        mapped_paths = v40.map_target_csvs(all_csv)
        if set(mapped_paths) != set(TARGET_LABELS):
            raise RuntimeError(f"could not uniquely resolve S07-S09: {mapped_paths}")

        assay_sets: dict[str, set[int]] = {}
        assay_meta: dict[str, dict] = {}
        for label in TARGET_LABELS:
            vals, meta = read_assay_indices(mapped_paths[label])
            assay_sets[label] = set(vals)
            assay_meta[label] = meta

        result = qualify(mapping, wt, classes, assay_sets, assay_meta)
        result["sources"] = {
            "pmcid": v40.PMCID,
            "doi": "10.1073/pnas.2221163120",
            "supplementary_url": v40.SUPP_URL,
            "supplement_zip_sha256": v40.sha256(archive),
            "author_repo": AUTHOR_REPO,
            "author_repo_commit": AUTHOR_COMMIT,
            "mapping_url": MAP_URL,
            "mapping_sha256": sha256_bytes(map_raw),
        }
        output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({
            "decision": result["decision"],
            "mapping_geometry": result["mapping_geometry"],
            "wt_mapping_indices": result["wt_mapping_indices"],
            "shared_missense_count": result["shared_missense_count"],
            "per_assay": {
                label: {
                    "rows": result["per_assay"][label]["rows_with_index"],
                    "present_missense": result["per_assay"][label]["present_missense"],
                    "missing_missense": result["per_assay"][label]["missing_missense_count"],
                    "missing_stop": result["per_assay"][label]["missing_stop_count"],
                }
                for label in TARGET_LABELS
            },
        }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
