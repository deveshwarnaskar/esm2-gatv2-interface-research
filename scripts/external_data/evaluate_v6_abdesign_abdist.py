"""Evaluate the frozen V6 AbDesign fallback with a leakage-controlled AbDist control.

Protocol was committed before this script is run:
  docs/V6_ABDESIGN_ABDIST_BASELINE_FREEZE_20261007.md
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

TABLE_SHA256 = "a7f0c8b8284f5f16d14ab75096c1bd25b2e4eac6a55bcc964bcc5424fbde5f6e"
MANIFEST_SHA256 = "da33fa7ccce03b4557d5f6871aba2376f8849575b518b2d849886e7096a7529b"
MPNN_EVAL_SHA256 = "085d8daa1150f9e9a69d2cdb2eed5b593d0df5874f2409b9da8084402afd89d9"
ABDIST_CODE_SHA256 = "9b7016336e646eb8d96293f253b08af0ad162d5f07cbd864ffb4ef1916086cf0"
ABDIST_COMMIT = "59846f10c464284a8b09016425ccebb6435122f8"
RADII = tuple(range(1, 9))
KS = (1, 2, 3, 5, 10, 20, 40)
SEED = 49317
BOOTSTRAPS = 10_000


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def fragment(seq: str, center: int, radius: int) -> str:
    left_span = min(center, radius)
    start = center - left_span
    end = center + radius + 1
    frag = seq[start:end]
    frag = "-" * (radius - left_span) + frag
    return frag + "-" * (2 * radius + 1 - len(frag))


def levenshtein_distance(a: str, b: str) -> int:
    """Exact Myers bit-parallel Levenshtein distance for short AbDist fragments."""
    if not a:
        return len(b)
    m = len(a)
    if m > 63:
        raise ValueError("AbDist fragment unexpectedly exceeds bit-parallel bound")
    mask = (1 << m) - 1
    peq = {}
    for i, c in enumerate(a):
        peq[c] = peq.get(c, 0) | (1 << i)
    pv, mv, score = mask, 0, m
    last = 1 << (m - 1)
    for c in b:
        eq = peq.get(c, 0)
        xv = eq | mv
        xh = ((((eq & pv) + pv) ^ pv) | eq) & mask
        ph = (mv | ~(xh | pv)) & mask
        mh = pv & xh
        if ph & last:
            score += 1
        elif mh & last:
            score -= 1
        ph = ((ph << 1) | 1) & mask
        mh = (mh << 1) & mask
        pv = (mh | ~(xv | ph)) & mask
        mv = ph & xv
    return int(score)


def rankdata_average(values: list[float]) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    start = 0
    while start < len(values):
        end = start + 1
        v = values[order[start]]
        while end < len(values) and values[order[end]] == v:
            end += 1
        avg = (start + 1 + end) / 2.0
        ranks[order[start:end]] = avg
        start = end
    return ranks


def corr(x: list[float], y: list[float], kind: str) -> tuple[float | None, str | None]:
    if len(x) < 2:
        return None, "fewer_than_two_rows"
    if len(set(x)) < 2:
        return None, "constant_model_score"
    if len(set(y)) < 2:
        return None, "constant_assay_outcome"
    xa = rankdata_average(x) if kind == "spearman" else np.asarray(x, dtype=float)
    ya = rankdata_average(y) if kind == "spearman" else np.asarray(y, dtype=float)
    sx, sy = float(np.std(xa)), float(np.std(ya))
    if sx == 0.0 or sy == 0.0:
        return None, "constant_input"
    v = float(np.corrcoef(xa, ya)[0, 1])
    return (v, None) if math.isfinite(v) else (None, "nonfinite_statistic")


def direction_accuracy(scores: list[float], ys: list[float]) -> dict:
    use = [(s, y) for s, y in zip(scores, ys) if y != 0.0]
    correct = sum((s > 0 and y > 0) or (s < 0 and y < 0) for s, y in use)
    return {
        "n_non_neutral": len(use),
        "model_score_ties": sum(s == 0.0 for s, _ in use),
        "correct": correct,
        "accuracy": correct / len(use) if use else None,
    }


def top_decile_enrichment(scores: list[float], ys: list[float]) -> dict:
    n = len(scores)
    k = max(1, math.ceil(0.10 * n))
    cutoff = sorted(scores, reverse=True)[k - 1]
    idx = [i for i, s in enumerate(scores) if s >= cutoff]
    whole = sum(y > 0 for y in ys) / n
    selected = sum(ys[i] > 0 for i in idx) / len(idx)
    return {
        "n": n, "k_nominal": k, "score_cutoff": cutoff, "selected": len(idx),
        "whole_beneficial_fraction": whole,
        "selected_beneficial_fraction": selected,
        "enrichment_ratio": selected / whole if whole > 0 else None,
    }


def mean_defined(vals) -> tuple[float | None, int]:
    x = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    return (float(np.mean(x)) if x else None, len(x))


def ci(vals: list[float]) -> list[float] | None:
    return [float(x) for x in np.quantile(np.asarray(vals), [0.025, 0.975])] if vals else None


def predict_indices(query_idx, train_idx, dist, y, source_index, k: int) -> dict[int, float]:
    out = {}
    train = list(train_idx)
    for qi in query_idx:
        nearest = sorted(train, key=lambda ti: (int(dist[qi, ti]), int(source_index[ti])))
        chosen = nearest[: min(k, len(nearest))]
        if not chosen:
            raise ValueError("empty training set")
        out[int(qi)] = float(np.mean(y[chosen]))
    return out


def pdb_mean_spearman(indices, pred, y, pdbs) -> float | None:
    by = defaultdict(list)
    for i in indices:
        by[pdbs[i]].append(i)
    vals = []
    for pdb in sorted(by):
        ii = by[pdb]
        v, _ = corr([pred[i] for i in ii], [float(y[i]) for i in ii], "spearman")
        if v is not None:
            vals.append(v)
    return float(np.mean(vals)) if vals else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--mpnn-evaluation", type=Path, required=True)
    ap.add_argument("--abdist-code", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    checks = {
        "table": (args.table, TABLE_SHA256),
        "manifest": (args.manifest, MANIFEST_SHA256),
        "mpnn_evaluation": (args.mpnn_evaluation, MPNN_EVAL_SHA256),
        "abdist_code": (args.abdist_code, ABDIST_CODE_SHA256),
    }
    for name, (path, expected) in checks.items():
        got = sha256_file(path)
        if got != expected:
            raise ValueError(f"{name} checksum changed: {got}")

    manifest = json.loads(args.manifest.read_text())
    mpnn = json.loads(args.mpnn_evaluation.read_text())
    with args.table.open(newline="", encoding="utf-8") as f:
        raw = [r for r in csv.DictReader(f) if r["dataset"] == "AbDesign"]
    if len(raw) != 658 or {int(r["index"]) for r in raw} != set(range(658)):
        raise ValueError("frozen AbDesign source row set changed")
    src = {int(r["index"]): r for r in raw}
    mrows = {int(r["source_index"]): r for r in manifest["rows"]}
    if set(src) != set(mrows):
        raise ValueError("manifest/source row mismatch")

    records = []
    wt_by_pdb = {}
    for idx in sorted(src):
        s, m = src[idx], mrows[idx]
        seq = s["heavy_sequence"].strip().upper()
        pos = int(m["heavy_sequence_index_zero_based"])
        if seq[pos] != m["mut"] or m["wt"] != s["orig_residue"].upper():
            raise ValueError(f"mutation mapping mismatch {idx}")
        wt = seq[:pos] + m["wt"] + seq[pos + 1:]
        pdb = m["pdb_name"]
        if pdb in wt_by_pdb and wt_by_pdb[pdb] != wt:
            raise ValueError(f"inconsistent reconstructed WT heavy sequence {pdb}")
        wt_by_pdb[pdb] = wt
        ratio = float(s["affinity"])
        if not math.isfinite(ratio) or ratio <= 0:
            raise ValueError(f"invalid assay value {idx}")
        expected_key = f"{s['pdb_name'].upper()}:H:{int(s['mutation_pos'])}:{s['orig_residue'].upper()}>{s['new_residue'].upper()}:{idx}"
        if m["row_key"] != expected_key:
            raise ValueError(f"row key mismatch {idx}")
        cluster = manifest["structures"][pdb]["sequence_sha256"]["A"]
        records.append({
            "source_index": idx, "row_key": m["row_key"], "pdb": pdb,
            "cluster": cluster, "site": pos, "mut_seq": seq, "y": math.log(ratio),
        })

    if len(set(r["cluster"] for r in records)) != 13:
        raise ValueError("expected 13 frozen antigen clusters")
    n = len(records)
    y = np.asarray([r["y"] for r in records], dtype=float)
    source_index = np.asarray([r["source_index"] for r in records], dtype=int)
    pdbs = [r["pdb"] for r in records]
    clusters = [r["cluster"] for r in records]
    cluster_ids = sorted(set(clusters))
    idx_by_cluster = {c: np.asarray([i for i, x in enumerate(clusters) if x == c], dtype=int) for c in cluster_ids}

    distances = {}
    for radius in RADII:
        frags = [fragment(r["mut_seq"], r["site"], radius) for r in records]
        d = np.zeros((n, n), dtype=np.uint8)
        for i in range(n):
            fi = frags[i]
            for j in range(i + 1, n):
                v = levenshtein_distance(fi, frags[j])
                d[i, j] = d[j, i] = v
        distances[radius] = d

    outer_predictions = {}
    outer_choices = []
    all_idx = np.arange(n, dtype=int)
    for outer_cluster in cluster_ids:
        outer_test = idx_by_cluster[outer_cluster]
        outer_train = np.asarray([i for i in all_idx if clusters[i] != outer_cluster], dtype=int)
        inner_clusters = [c for c in cluster_ids if c != outer_cluster]
        scored = []
        for radius in RADII:
            dist = distances[radius]
            for k in KS:
                inner_pred = {}
                for inner_cluster in inner_clusters:
                    q = idx_by_cluster[inner_cluster]
                    train = np.asarray([i for i in outer_train if clusters[i] != inner_cluster], dtype=int)
                    inner_pred.update(predict_indices(q, train, dist, y, source_index, k))
                objective = pdb_mean_spearman(outer_train, inner_pred, y, pdbs)
                scored.append((float("-inf") if objective is None else objective, radius, k))
        best_score = max(x[0] for x in scored)
        candidates = [x for x in scored if x[0] == best_score]
        _, radius, k = min(candidates, key=lambda x: (x[1], x[2]))
        pred = predict_indices(outer_test, outer_train, distances[radius], y, source_index, k)
        outer_predictions.update(pred)
        outer_choices.append({
            "outer_cluster": outer_cluster, "test_rows": int(len(outer_test)),
            "train_rows": int(len(outer_train)), "radius": int(radius), "k": int(k),
            "inner_equal_pdb_mean_spearman": None if best_score == float("-inf") else float(best_score),
        })

    if set(outer_predictions) != set(range(n)):
        raise ValueError("outer CV did not predict every frozen row exactly once")
    pred_scores = [outer_predictions[i] for i in range(n)]

    by_pdb = defaultdict(list)
    for i, r in enumerate(records):
        by_pdb[r["pdb"]].append(i)
    per_pdb = []
    for pdb in sorted(by_pdb):
        ii = by_pdb[pdb]
        scores = [pred_scores[i] for i in ii]
        ys = [float(y[i]) for i in ii]
        sp, spr = corr(scores, ys, "spearman")
        pe, per = corr(scores, ys, "pearson")
        per_pdb.append({
            "pdb_name": pdb, "n": len(ii), "spearman": sp,
            "spearman_undefined_reason": spr, "pearson": pe,
            "pearson_undefined_reason": per,
            "direction": direction_accuracy(scores, ys),
            "top_decile_beneficial": top_decile_enrichment(scores, ys),
        })

    mean_sp, n_sp = mean_defined([r["spearman"] for r in per_pdb])
    mean_pe, n_pe = mean_defined([r["pearson"] for r in per_pdb])
    mean_dir, n_dir = mean_defined([r["direction"]["accuracy"] for r in per_pdb])
    mean_enr, n_enr = mean_defined([r["top_decile_beneficial"]["enrichment_ratio"] for r in per_pdb])

    mpnn_by_pdb = {r["pdb_name"]: r for r in mpnn["per_pdb"]}
    for r in per_pdb:
        m = mpnn_by_pdb[r["pdb_name"]]
        r["abdist_minus_binder_spearman"] = None if r["spearman"] is None or m["binder"]["spearman"] is None else r["spearman"] - m["binder"]["spearman"]
        r["abdist_minus_complex_spearman"] = None if r["spearman"] is None or m["complex"]["spearman"] is None else r["spearman"] - m["complex"]["spearman"]

    stats = {r["pdb_name"]: r for r in per_pdb}
    pdb_clusters = defaultdict(list)
    for pdb in sorted(by_pdb):
        pdb_clusters[manifest["structures"][pdb]["sequence_sha256"]["A"]].append(pdb)
    rng = np.random.default_rng(SEED)
    b_sp, b_pe, b_db, b_dc = [], [], [], []
    for _ in range(BOOTSTRAPS):
        sampled = rng.choice(sorted(pdb_clusters), size=len(pdb_clusters), replace=True)
        ps = [p for c in sampled for p in pdb_clusters[c]]
        vals = [stats[p]["spearman"] for p in ps if stats[p]["spearman"] is not None]
        if vals: b_sp.append(float(np.mean(vals)))
        vals = [stats[p]["pearson"] for p in ps if stats[p]["pearson"] is not None]
        if vals: b_pe.append(float(np.mean(vals)))
        vals = [stats[p]["abdist_minus_binder_spearman"] for p in ps if stats[p]["abdist_minus_binder_spearman"] is not None]
        if vals: b_db.append(float(np.median(vals)))
        vals = [stats[p]["abdist_minus_complex_spearman"] for p in ps if stats[p]["abdist_minus_complex_spearman"] is not None]
        if vals: b_dc.append(float(np.median(vals)))

    aggregate = {
        "mean_spearman": mean_sp, "defined_spearman_pdbs": n_sp,
        "mean_pearson": mean_pe, "defined_pearson_pdbs": n_pe,
        "mean_direction_accuracy": mean_dir, "defined_direction_pdbs": n_dir,
        "mean_top_decile_beneficial_enrichment": mean_enr, "defined_enrichment_pdbs": n_enr,
        "cluster_bootstrap": {
            "cluster_count": 13, "repeats": BOOTSTRAPS, "seed": SEED,
            "mean_spearman_ci95": ci(b_sp), "mean_pearson_ci95": ci(b_pe),
            "median_abdist_minus_binder_spearman_ci95": ci(b_db),
            "median_abdist_minus_complex_spearman_ci95": ci(b_dc),
        },
    }
    db = [r["abdist_minus_binder_spearman"] for r in per_pdb if r["abdist_minus_binder_spearman"] is not None]
    dc = [r["abdist_minus_complex_spearman"] for r in per_pdb if r["abdist_minus_complex_spearman"] is not None]
    aggregate["median_abdist_minus_binder_spearman"] = float(np.median(db)) if db else None
    aggregate["median_abdist_minus_complex_spearman"] = float(np.median(dc)) if dc else None

    result = {
        "schema_version": 1,
        "protocol": "V6_ABDESIGN_ABDIST_NESTED_CLUSTER_CV_20261007",
        "abdist_commit": ABDIST_COMMIT, "abdist_code_sha256": ABDIST_CODE_SHA256,
        "source_table_sha256": TABLE_SHA256, "blind_manifest_sha256": MANIFEST_SHA256,
        "mpnn_evaluation_sha256": MPNN_EVAL_SHA256,
        "radii": list(RADII), "k_values": list(KS),
        "endpoint": "log(elisa_mut_to_wt_ratio); source-specific ELISA functional outcome, not Kd or direct affinity",
        "rows_evaluated": 658, "pdbs_evaluated": 14, "antigen_sequence_clusters": 13,
        "outer_split": "leave-one-frozen-antigen-sequence-cluster-out",
        "inner_selection": "leave-one-training-antigen-sequence-cluster-out; maximize equal-PDB mean Spearman",
        "assay_trained_sequence_only_control": True,
        "equal_information_to_zero_shot_proteinmpnn": False,
        "original_validation_or_final_holdout_used": False,
        "novelty_claim": "NONE",
        "outer_hyperparameter_choices": outer_choices,
        "per_pdb": per_pdb, "aggregate": aggregate,
        "rows": [{
            "source_index": records[i]["source_index"], "row_key": records[i]["row_key"],
            "pdb_name": records[i]["pdb"], "antigen_cluster": records[i]["cluster"],
            "prediction": pred_scores[i],
        } for i in range(n)],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"aggregate": aggregate, "outer_choices": outer_choices}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
