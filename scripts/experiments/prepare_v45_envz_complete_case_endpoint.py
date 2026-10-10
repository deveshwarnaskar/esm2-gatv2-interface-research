#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import tempfile
import zipfile
from pathlib import Path

import requests

HERE = Path(__file__).resolve().parent


def _load(name: str, filename: str):
    path = HERE / filename
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


v40 = _load("v40_envz", "audit_v40_envz_sources.py")
v43 = _load("v43_envz", "qualify_v43_envz_mutation_mapping.py")

EXPECTED_SHARED_MISSENSE = 1121
CONTEXTS = {
    "Dataset S07": "OmpR",
    "Dataset S08": "RstA",
    "Dataset S09": "CpxR",
}
EXPECTED_MISSING_S07 = {
    "D44M", "E39I", "E39N", "E53I", "E53N", "I56D", "L25Y", "N42F", "N42M",
    "N42Q", "N49F", "N49W", "Q54D", "Q54F", "Q54I", "R60Q", "S40M", "T6Q", "Y36I",
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_mean_on(path: Path) -> tuple[dict[int, float], dict]:
    raw = path.read_bytes()
    reader = csv.DictReader(raw.decode("utf-8-sig").splitlines())
    if not reader.fieldnames or "index" not in reader.fieldnames or "mean_on" not in reader.fieldnames:
        raise ValueError(f"required index/mean_on columns absent in {path.name}: {reader.fieldnames}")
    values: dict[int, float] = {}
    for row in reader:
        idx_cell = str(row.get("index", "")).strip()
        mean_cell = str(row.get("mean_on", "")).strip()
        if not idx_cell or not mean_cell:
            raise ValueError(f"missing index or mean_on in {path.name}")
        idx_float = float(idx_cell)
        if not idx_float.is_integer():
            raise ValueError(f"non-integer index {idx_cell!r} in {path.name}")
        idx = int(idx_float)
        mean_on = float(mean_cell)
        if not math.isfinite(mean_on):
            raise ValueError(f"non-finite mean_on for index {idx} in {path.name}")
        if idx in values:
            raise ValueError(f"duplicate assay index {idx} in {path.name}")
        values[idx] = mean_on
    return values, {
        "filename": path.name,
        "sha256": sha256_bytes(raw),
        "rows": len(values),
    }


def build_endpoint(mapping: dict[int, str], classes: dict[int, dict], assay_values: dict[str, dict[int, float]], assay_meta: dict[str, dict]) -> dict:
    wt_indices = [idx for idx, rec in classes.items() if rec["class"] == "WT"]
    if len(wt_indices) != 1:
        raise ValueError(f"expected exactly one WT index, got {wt_indices}")
    wt_idx = wt_indices[0]
    missense = {idx for idx, rec in classes.items() if rec["class"] == "MISSENSE"}
    shared = set.intersection(*(missense & set(assay_values[label]) for label in CONTEXTS))
    if len(shared) != EXPECTED_SHARED_MISSENSE:
        raise ValueError(f"shared missense count changed: {len(shared)}")

    missing_s07 = {classes[i]["mutation_key"] for i in missense - set(assay_values["Dataset S07"])}
    if missing_s07 != EXPECTED_MISSING_S07:
        raise ValueError(f"S07 missing-missense identity changed: {sorted(missing_s07)}")
    for label in ("Dataset S08", "Dataset S09"):
        missing = missense - set(assay_values[label])
        if missing:
            raise ValueError(f"{label} unexpectedly missing {len(missing)} missense variants")

    wt_mean_on = {}
    for label in CONTEXTS:
        if wt_idx not in assay_values[label]:
            raise ValueError(f"WT index {wt_idx} absent from {label}")
        wt_mean_on[label] = assay_values[label][wt_idx]

    records = []
    mutation_keys_seen = set()
    for idx in sorted(shared, key=lambda i: (classes[i]["position_local_1based"], classes[i]["mutant"], i)):
        rec = classes[idx]
        key = rec["mutation_key"]
        if key in mutation_keys_seen:
            raise ValueError(f"duplicate physical mutation key {key}")
        mutation_keys_seen.add(key)
        centered = {
            CONTEXTS[label]: assay_values[label][idx] - wt_mean_on[label]
            for label in CONTEXTS
        }
        if not all(math.isfinite(x) for x in centered.values()):
            raise ValueError(f"non-finite centered endpoint for {key}")
        records.append({
            "mapping_index": idx,
            "mutation_key_domain_local": key,
            "position_domain_local_1based": rec["position_local_1based"],
            "wt": rec["wt"],
            "mutant": rec["mutant"],
            "mean_on_log10_fluorescence": {
                CONTEXTS[label]: assay_values[label][idx] for label in CONTEXTS
            },
            "wt_centered_mean_on": centered,
        })

    checks = {
        "exact_1121_complete_case_missense": len(records) == EXPECTED_SHARED_MISSENSE,
        "unique_physical_mutation_keys": len(mutation_keys_seen) == EXPECTED_SHARED_MISSENSE,
        "wt_present_all_contexts": all(wt_idx in assay_values[label] for label in CONTEXTS),
        "s07_missing_exact_frozen_19": missing_s07 == EXPECTED_MISSING_S07,
        "s08_full_1140": len(missense & set(assay_values["Dataset S08"])) == 1140,
        "s09_full_1140": len(missense & set(assay_values["Dataset S09"])) == 1140,
        "all_centered_values_finite": all(
            math.isfinite(v)
            for r in records
            for v in r["wt_centered_mean_on"].values()
        ),
    }
    if not all(checks.values()):
        raise RuntimeError(f"endpoint checks failed: {checks}")

    return {
        "analysis": "V45 source-derived EnvZ complete-case endpoint preparation; no architecture score",
        "endpoint_contract": {
            "cohort": "V43 exact three-way shared canonical missense complete cases",
            "n_mutations": EXPECTED_SHARED_MISSENSE,
            "contexts": list(CONTEXTS.values()),
            "raw_measurement": "Gaussian-fit mean_on location on log10 reporter-fluorescence axis",
            "symmetric_endpoint": "mean_on(context, mutation) - mean_on(context, WT)",
            "claim_scope": "EnvZ mutation-to-reporter-response landscape completion; not direct binding affinity and not OmpR-normalized cross-talk",
        },
        "wt_mapping_index": wt_idx,
        "wt_sequence_60aa": mapping[wt_idx],
        "wt_mean_on_log10_fluorescence": {CONTEXTS[label]: wt_mean_on[label] for label in CONTEXTS},
        "assays": {CONTEXTS[label]: assay_meta[label] for label in CONTEXTS},
        "checks": checks,
        "missing_s07_missense_keys": sorted(missing_s07),
        "records": records,
        "protected_final_holdout_sealed": True,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="results/v45_envz_complete_case_endpoint_20261010/endpoint.json")
    args = ap.parse_args()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="v45_envz_") as td:
        temp = Path(td)
        session = requests.Session()
        map_resp = session.get(v43.MAP_URL, timeout=120)
        map_resp.raise_for_status()
        map_raw = map_resp.content
        mapping, wt, classes = v43.parse_mapping(map_raw)
        if wt != v43.infer_wt(list(mapping.values())):
            raise RuntimeError("WT inference is not deterministic")
        if v43.geometry_summary(classes) != {
            "total": 1201, "WT": 1, "MISSENSE": 1140, "STOP": 60, "INVALID": 0
        }:
            raise RuntimeError("pinned mutation-map geometry changed")

        archive = v40.download_supplements(temp)
        extract = temp / "extract"
        extract.mkdir()
        with zipfile.ZipFile(archive) as zf:
            v40.safe_extract_zip(zf, extract)
        csvs = sorted(p for p in extract.rglob("*") if p.is_file() and p.suffix.lower() == ".csv")
        paths = v40.map_target_csvs(csvs)
        if set(paths) != set(CONTEXTS):
            raise RuntimeError(f"failed to resolve S07-S09 exactly: {paths}")

        assay_values = {}
        assay_meta = {}
        for label in CONTEXTS:
            assay_values[label], assay_meta[label] = read_mean_on(paths[label])

        result = build_endpoint(mapping, classes, assay_values, assay_meta)
        result["sources"] = {
            "doi": "10.1073/pnas.2221163120",
            "pmcid": "PMC10160972",
            "author_repo": v43.AUTHOR_REPO,
            "author_repo_commit": v43.AUTHOR_COMMIT,
            "mapping_sha256": sha256_bytes(map_raw),
            "supplement_zip_sha256": v40.sha256(archive),
        }
        output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({
            "n_mutations": len(result["records"]),
            "wt_mapping_index": result["wt_mapping_index"],
            "wt_mean_on": result["wt_mean_on_log10_fluorescence"],
            "checks": result["checks"],
        }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
