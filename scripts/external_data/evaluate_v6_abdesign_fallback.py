"""Evaluate frozen blind V6 AbDesign ProteinMPNN predictions against ELISA outcomes.

The model predictions are already committed/frozen before this script reads any
assay value. Raw source assay rows are not copied into the repository output;
only preregistered aggregate/per-PDB statistics are written.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import warnings
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import ConstantInputWarning, pearsonr, spearmanr

TABLE_SHA256 = "a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e"
BLIND_MANIFEST_SHA256 = "da33fa7ccce03b4557d5f6871aba2376f8849575b518b2d849886e7096a7529b"
BLIND_PREDICTION_SHA256 = "d8e86a9309b1ff89e86044803113939c13963a5ba179fcb70b64f87534a3ac3b"
SEED = 49317
BOOTSTRAPS = 10_000


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def corr(x: list[float], y: list[float], kind: str) -> tuple[float | None, str | None]:
    if len(x) < 2:
        return None, "fewer_than_two_rows"
    if len(set(x)) < 2:
        return None, "constant_model_score"
    if len(set(y)) < 2:
        return None, "constant_assay_outcome"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConstantInputWarning)
        result = spearmanr(x, y) if kind == "spearman" else pearsonr(x, y)
    value = float(result.statistic)
    if not math.isfinite(value):
        return None, "nonfinite_statistic"
    return value, None


def direction_accuracy(scores: list[float], ys: list[float]) -> dict:
    usable = [(s, y) for s, y in zip(scores, ys) if y != 0.0]
    ties = sum(s == 0.0 for s, _ in usable)
    correct = sum((s > 0 and y > 0) or (s < 0 and y < 0) for s, y in usable)
    return {
        "n_non_neutral": len(usable),
        "model_score_ties": ties,
        "correct": correct,
        "accuracy": (correct / len(usable)) if usable else None,
    }


def top_decile_enrichment(scores: list[float], ys: list[float]) -> dict:
    n = len(scores)
    if n == 0:
        return {"n": 0, "k_nominal": 0, "selected": 0, "whole_beneficial_fraction": None,
                "selected_beneficial_fraction": None, "enrichment_ratio": None}
    k = max(1, math.ceil(0.10 * n))
    ordered = sorted(scores, reverse=True)
    cutoff = ordered[k - 1]
    selected_idx = [i for i, s in enumerate(scores) if s >= cutoff]
    whole = sum(y > 0 for y in ys) / n
    selected = sum(ys[i] > 0 for i in selected_idx) / len(selected_idx)
    return {
        "n": n,
        "k_nominal": k,
        "score_cutoff": cutoff,
        "selected": len(selected_idx),
        "whole_beneficial_fraction": whole,
        "selected_beneficial_fraction": selected,
        "enrichment_ratio": (selected / whole) if whole > 0 else None,
    }


def mean_defined(vals: list[float | None]) -> tuple[float | None, int]:
    clean = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    return ((sum(clean) / len(clean)) if clean else None, len(clean))


def quantile_ci(values: list[float]) -> list[float] | None:
    clean = [v for v in values if math.isfinite(v)]
    if not clean:
        return None
    return [float(x) for x in np.quantile(np.asarray(clean), [0.025, 0.975])]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--predictions", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    if sha256_file(args.table) != TABLE_SHA256:
        raise ValueError("pinned AbDesign source table checksum changed")
    if sha256_file(args.manifest) != BLIND_MANIFEST_SHA256:
        raise ValueError("blind manifest checksum changed")
    if sha256_file(args.predictions) != BLIND_PREDICTION_SHA256:
        raise ValueError("blind prediction checksum changed")

    manifest = json.loads(args.manifest.read_text())
    pred = json.loads(args.predictions.read_text())
    if pred.get("assay_outcomes_read") is not False or pred.get("model_selection_performed") is not False:
        raise ValueError("prediction artifact is not the frozen blind artifact")
    if pred.get("blind_manifest_sha256") != BLIND_MANIFEST_SHA256:
        raise ValueError("prediction/manifest mismatch")

    with args.table.open(newline="", encoding="utf-8") as f:
        raw = [r for r in csv.DictReader(f) if r["dataset"] == "AbDesign"]
    if len(raw) != 658 or {int(r["index"]) for r in raw} != set(range(658)):
        raise ValueError("AbDesign source row set changed")
    by_index = {int(r["index"]): r for r in raw}
    preds = {int(r["source_index"]): r for r in pred["rows"]}
    if len(preds) != 658 or set(preds) != set(by_index):
        raise ValueError("prediction/source index join is not exactly 658 rows")

    rows_by_pdb: dict[str, list[dict]] = defaultdict(list)
    schema_failures: list[dict] = []
    for idx in sorted(preds):
        p = preds[idx]
        s = by_index[idx]
        expected_key = f"{s['pdb_name'].upper()}:H:{int(s['mutation_pos'])}:{s['orig_residue'].upper()}>{s['new_residue'].upper()}:{idx}"
        if p["row_key"] != expected_key:
            raise ValueError(f"row key mismatch at source index {idx}")
        if p["pdb_name"] != s["pdb_name"].upper() or p["wt"] != s["orig_residue"].upper() or p["mut"] != s["new_residue"].upper():
            raise ValueError(f"prediction/source mutation mismatch at source index {idx}")
        try:
            ratio = float(s["affinity"])
        except Exception:
            schema_failures.append({"source_index": idx, "reason": "non_numeric_assay_value"})
            continue
        if not math.isfinite(ratio) or ratio <= 0:
            schema_failures.append({"source_index": idx, "reason": "nonpositive_or_nonfinite_assay_value"})
            continue
        rows_by_pdb[p["pdb_name"]].append({
            "y": math.log(ratio),
            "binder": float(p["binder_log_odds_mut_wt"]),
            "complex": float(p["complex_log_odds_mut_wt"]),
        })

    if schema_failures:
        raise ValueError(f"assay measurement schema failures present: {schema_failures[:10]}")
    if sum(map(len, rows_by_pdb.values())) != 658 or len(rows_by_pdb) != 14:
        raise ValueError("joined evaluated cohort is not exactly 658 rows / 14 PDBs")

    per_pdb = []
    for pdb in sorted(rows_by_pdb):
        rr = rows_by_pdb[pdb]
        ys = [r["y"] for r in rr]
        b = [r["binder"] for r in rr]
        c = [r["complex"] for r in rr]
        b_s, b_sr = corr(b, ys, "spearman")
        c_s, c_sr = corr(c, ys, "spearman")
        b_p, b_pr = corr(b, ys, "pearson")
        c_p, c_pr = corr(c, ys, "pearson")
        delta = (c_s - b_s) if b_s is not None and c_s is not None else None
        per_pdb.append({
            "pdb_name": pdb,
            "n": len(rr),
            "binder": {
                "spearman": b_s, "spearman_undefined_reason": b_sr,
                "pearson": b_p, "pearson_undefined_reason": b_pr,
                "direction": direction_accuracy(b, ys),
                "top_decile_beneficial": top_decile_enrichment(b, ys),
            },
            "complex": {
                "spearman": c_s, "spearman_undefined_reason": c_sr,
                "pearson": c_p, "pearson_undefined_reason": c_pr,
                "direction": direction_accuracy(c, ys),
                "top_decile_beneficial": top_decile_enrichment(c, ys),
            },
            "complex_minus_binder_spearman": delta,
        })

    # Exact antigen sequence clusters were frozen before outcome inspection.
    pdb_to_cluster = {pdb: manifest["structures"][pdb]["sequence_sha256"]["A"] for pdb in manifest["structures"]}
    clusters: dict[str, list[str]] = defaultdict(list)
    for pdb, cluster in pdb_to_cluster.items():
        clusters[cluster].append(pdb)
    if len(clusters) != 13:
        raise ValueError(f"expected 13 antigen sequence clusters, got {len(clusters)}")
    stats = {r["pdb_name"]: r for r in per_pdb}

    aggregate = {}
    for arm in ("binder", "complex"):
        aggregate[arm] = {}
        for metric in ("spearman", "pearson"):
            value, ndef = mean_defined([r[arm][metric] for r in per_pdb])
            aggregate[arm][f"mean_{metric}"] = value
            aggregate[arm][f"defined_{metric}_pdbs"] = ndef
            aggregate[arm][f"undefined_{metric}_pdbs"] = 14 - ndef
        for metric_path, out_name in (
            (("direction", "accuracy"), "mean_direction_accuracy"),
            (("top_decile_beneficial", "enrichment_ratio"), "mean_top_decile_beneficial_enrichment"),
        ):
            value, ndef = mean_defined([r[arm][metric_path[0]][metric_path[1]] for r in per_pdb])
            aggregate[arm][out_name] = value
            aggregate[arm][out_name + "_defined_pdbs"] = ndef

    deltas = [r["complex_minus_binder_spearman"] for r in per_pdb if r["complex_minus_binder_spearman"] is not None]
    aggregate["paired_complex_minus_binder_spearman"] = {
        "defined_pdbs": len(deltas),
        "median": float(np.median(deltas)) if deltas else None,
        "mean": float(np.mean(deltas)) if deltas else None,
    }

    cluster_ids = sorted(clusters)
    rng = np.random.default_rng(SEED)
    boot_b_s, boot_c_s, boot_b_p, boot_c_p, boot_delta = [], [], [], [], []
    missing = {"binder_spearman": 0, "complex_spearman": 0, "binder_pearson": 0, "complex_pearson": 0, "delta_median": 0}
    for _ in range(BOOTSTRAPS):
        sampled = rng.choice(cluster_ids, size=len(cluster_ids), replace=True)
        pdbs = [p for cid in sampled for p in clusters[cid]]
        series = {
            "binder_spearman": [stats[p]["binder"]["spearman"] for p in pdbs],
            "complex_spearman": [stats[p]["complex"]["spearman"] for p in pdbs],
            "binder_pearson": [stats[p]["binder"]["pearson"] for p in pdbs],
            "complex_pearson": [stats[p]["complex"]["pearson"] for p in pdbs],
        }
        targets = {
            "binder_spearman": boot_b_s, "complex_spearman": boot_c_s,
            "binder_pearson": boot_b_p, "complex_pearson": boot_c_p,
        }
        for key, vals in series.items():
            clean = [float(v) for v in vals if v is not None]
            if clean:
                targets[key].append(float(np.mean(clean)))
            else:
                missing[key] += 1
        ds = [stats[p]["complex_minus_binder_spearman"] for p in pdbs]
        clean_d = [float(v) for v in ds if v is not None]
        if clean_d:
            boot_delta.append(float(np.median(clean_d)))
        else:
            missing["delta_median"] += 1

    aggregate["cluster_bootstrap"] = {
        "cluster_count": 13,
        "repeats": BOOTSTRAPS,
        "seed": SEED,
        "binder_mean_spearman_ci95": quantile_ci(boot_b_s),
        "complex_mean_spearman_ci95": quantile_ci(boot_c_s),
        "binder_mean_pearson_ci95": quantile_ci(boot_b_p),
        "complex_mean_pearson_ci95": quantile_ci(boot_c_p),
        "paired_median_complex_minus_binder_spearman_ci95": quantile_ci(boot_delta),
        "null_replicates": missing,
    }

    result = {
        "schema_version": 1,
        "protocol": "V6_ABDESIGN_FALLBACK_EVALUATION_20261007",
        "source_table_sha256": TABLE_SHA256,
        "blind_manifest_sha256": BLIND_MANIFEST_SHA256,
        "blind_prediction_sha256": BLIND_PREDICTION_SHA256,
        "endpoint": "log(elisa_mut_to_wt_ratio); source-specific ELISA functional outcome, not Kd or direct affinity",
        "rows_evaluated": 658,
        "pdbs_evaluated": 14,
        "antigen_sequence_clusters": 13,
        "measurement_schema_failures": [],
        "raw_assay_values_redistributed": False,
        "original_validation_or_final_holdout_used": False,
        "model_selection_performed": False,
        "novelty_claim": "NONE",
        "per_pdb": per_pdb,
        "aggregate": aggregate,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"aggregate": aggregate, "rows": 658, "pdbs": 14}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
