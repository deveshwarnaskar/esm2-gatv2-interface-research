#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
import math
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from interface_esm.acst import TransferExpert, default_experts, predict_profile

ASSAYS = (
    "BindingPCA RAF1RBD",
    "BindingPCA PIK3CGRBD",
    "BindingPCA RALGDSRBD",
    "BindingPCA SOS1",
    "BindingPCA DARPin K27",
    "BindingPCA DARPin K55",
)
SOURCE_SHA256 = "10dd1e5f2c32f1d7dd02c0da514dc12c32084659fe7d7e3f1df702c7eec5a4a3"
EXPECTED_COMMON = 2566
EXPECTED_POSITIONS = 171
CALIBRATION_BUDGET = 19
BOOTSTRAP_REPEATS = 20_000
SEED = 20261010
NS = {
    "a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _cell_value(cell, shared):
    typ = cell.attrib.get("t")
    value = cell.find("a:v", NS)
    raw = "" if value is None else (value.text or "")
    if typ == "s" and raw:
        return shared[int(raw)]
    if typ == "inlineStr":
        return "".join(t.text or "" for t in cell.findall(".//a:t", NS))
    return raw


def iter_sheet_rows(path: Path, sheet_name: str):
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for item in root.findall("a:si", NS):
                shared.append("".join(t.text or "" for t in item.findall(".//a:t", NS)))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        relmap = {x.attrib["Id"]: x.attrib["Target"] for x in rels}
        target = None
        for sheet in wb.find("a:sheets", NS):
            if sheet.attrib["name"] == sheet_name:
                rid = sheet.attrib["{" + NS["r"] + "}id"]
                target = "xl/" + relmap[rid].lstrip("/")
                break
        if target is None:
            raise ValueError(f"sheet {sheet_name!r} not found")
        with z.open(target) as fh:
            for _, row in ET.iterparse(fh, events=("end",)):
                if row.tag != "{" + NS["a"] + "}row":
                    continue
                out = {}
                for cell in row.findall("a:c", NS):
                    ref = cell.attrib.get("r", "")
                    col = "".join(ch for ch in ref if ch.isalpha())
                    out[col] = _cell_value(cell, shared)
                yield out
                row.clear()


def load_common_single_matrix(path: Path):
    rows = iter(iter_sheet_rows(path, "TableS4"))
    header = next(rows)
    col_for = {name: col for col, name in header.items()}
    required = {"aa_seq", "WT", "nor_fitness", "nor_fitness_sigma", "assay"}
    if not required <= set(col_for):
        raise ValueError(f"missing TableS4 columns: {sorted(required - set(col_for))}")

    wanted = set(ASSAYS)
    wt = {}
    raw = []
    for row in rows:
        assay = row.get(col_for["assay"], "")
        if assay not in wanted:
            continue
        seq = row.get(col_for["aa_seq"], "")
        if seq and row.get(col_for["WT"], "") in ("1", "TRUE", "True", "true"):
            wt[assay] = seq
        nf_text = row.get(col_for["nor_fitness"], "")
        sig_text = row.get(col_for["nor_fitness_sigma"], "")
        if not seq or nf_text in ("", "NA") or sig_text in ("", "NA"):
            continue
        try:
            fit = float(nf_text); sigma = float(sig_text)
        except ValueError:
            continue
        if not (math.isfinite(fit) and math.isfinite(sigma) and sigma > 0):
            continue
        raw.append((assay, seq, fit, sigma))

    if set(wt) != wanted:
        raise ValueError(f"missing WT sequences for {sorted(wanted - set(wt))}")
    if len({wt[a] for a in ASSAYS}) != 1 or {len(wt[a]) for a in ASSAYS} != {187}:
        raise ValueError("six primary assays do not share the expected 187-aa WT")

    buckets = {a: {} for a in ASSAYS}
    for assay, seq, fit, sigma in raw:
        base = wt[assay]
        if len(seq) != len(base):
            continue
        diffs = [(i + 1, base[i], seq[i]) for i in range(len(base)) if base[i] != seq[i]]
        if len(diffs) != 1:
            continue
        key = diffs[0]
        buckets[assay].setdefault(key, []).append((fit, sigma))

    maps = {a: {} for a in ASSAYS}
    for assay in ASSAYS:
        for key, measurements in buckets[assay].items():
            values = np.asarray([x[0] for x in measurements], dtype=np.float64)
            sigmas = np.asarray([x[1] for x in measurements], dtype=np.float64)
            weights = 1.0 / (sigmas ** 2)
            maps[assay][key] = float(np.sum(values * weights) / np.sum(weights))

    common = set.intersection(*(set(maps[a]) for a in ASSAYS))
    keys = sorted(common, key=lambda k: (k[0], k[1], k[2]))
    if len(keys) != EXPECTED_COMMON:
        raise ValueError(f"common single-mutant count changed: {len(keys)}")
    if len({k[0] for k in keys}) != EXPECTED_POSITIONS:
        raise ValueError("common-position count changed")
    y = np.asarray([[maps[a][k] for k in keys] for a in ASSAYS], dtype=np.float64)
    if y.shape != (6, EXPECTED_COMMON) or not np.isfinite(y).all():
        raise ValueError("invalid six-partner matrix")
    return keys, y


def rankdata(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=np.float64)
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and x[order[j]] == x[order[i]]:
            j += 1
        ranks[order[i:j]] = (i + j - 1) / 2.0
        i = j
    return ranks


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra, rb = rankdata(a), rankdata(b)
    ra -= ra.mean(); rb -= rb.mean()
    den = float(np.linalg.norm(ra) * np.linalg.norm(rb))
    return float((ra @ rb) / den) if den > 0 else float("nan")


def centered_rmse(obs: np.ndarray, pred: np.ndarray) -> float:
    o = obs - obs.mean(); p = pred - pred.mean()
    return float(np.sqrt(np.mean((o - p) ** 2)))


def topk_overlap(obs: np.ndarray, pred: np.ndarray, k: int = 50) -> float:
    k = min(k, len(obs))
    oi = set(np.argsort(obs, kind="mergesort")[-k:].tolist())
    pi = set(np.argsort(pred, kind="mergesort")[-k:].tolist())
    return len(oi & pi) / k


def variance_probes(source: np.ndarray, budget: int = CALIBRATION_BUDGET) -> np.ndarray:
    var = np.var(source, axis=0)
    # Stable descending sort means exact ties follow deterministic mutation-key order.
    return np.argsort(-var, kind="mergesort")[:budget]


def complement(n: int, idx: np.ndarray) -> np.ndarray:
    mask = np.ones(n, dtype=bool); mask[idx] = False
    return np.flatnonzero(mask)


def choose_expert(train_profiles: np.ndarray):
    experts = default_experts()
    scores = [[] for _ in experts]
    for pseudo in range(train_profiles.shape[0]):
        src_idx = [i for i in range(train_profiles.shape[0]) if i != pseudo]
        src = train_profiles[src_idx]
        target = train_profiles[pseudo]
        cal = variance_probes(src)
        ev = complement(train_profiles.shape[1], cal)
        for j, expert in enumerate(experts):
            pred = predict_profile(src, target[cal], cal, expert)
            scores[j].append(spearman(target[ev], pred[ev]))
    macro = np.asarray([np.mean(s) for s in scores], dtype=np.float64)
    best = int(np.argmax(macro))
    ranking = sorted(
        [
            {"kind": experts[i].kind, "parameter": experts[i].parameter,
             "inner_macro_spearman": float(macro[i])}
            for i in range(len(experts))
        ],
        key=lambda d: (-d["inner_macro_spearman"],
                       list(experts).index(TransferExpert(d["kind"], d["parameter"]))),
    )
    return experts[best], ranking


def bootstrap(values: np.ndarray, rng: np.random.Generator):
    values = np.asarray(values, dtype=np.float64)
    idx = rng.integers(0, len(values), size=(BOOTSTRAP_REPEATS, len(values)))
    means = values[idx].mean(axis=1)
    return {
        "mean": float(values.mean()),
        "ci95": [float(np.quantile(means, 0.025)), float(np.quantile(means, 0.975))],
        "repeats": BOOTSTRAP_REPEATS,
        "seed": SEED,
        "unit": "held_out_partner",
    }


def key_json(key):
    return {"position_1based": int(key[0]), "wt": key[1], "mut": key[2]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table4", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    source = Path(args.table4)
    actual_hash = sha256(source)
    if actual_hash != SOURCE_SHA256:
        raise RuntimeError(f"source SHA256 mismatch: {actual_hash}")
    keys, y = load_common_single_matrix(source)

    acst_s, cons_s = [], []
    acst_r, cons_r = [], []
    acst_t, cons_t = [], []
    folds = {}
    for heldout in range(len(ASSAYS)):
        train_idx = [i for i in range(len(ASSAYS)) if i != heldout]
        src = y[train_idx]
        target = y[heldout]
        expert, inner = choose_expert(src)
        cal = variance_probes(src)
        ev = complement(y.shape[1], cal)
        if len(cal) != CALIBRATION_BUDGET or len(ev) != EXPECTED_COMMON - CALIBRATION_BUDGET:
            raise RuntimeError("calibration/evaluation size invariant failed")
        if set(cal.tolist()) & set(ev.tolist()):
            raise RuntimeError("calibration/evaluation overlap")
        pa = predict_profile(src, target[cal], cal, expert)
        pc = src.mean(axis=0)
        sa, sc = spearman(target[ev], pa[ev]), spearman(target[ev], pc[ev])
        ra, rc = centered_rmse(target[ev], pa[ev]), centered_rmse(target[ev], pc[ev])
        ta, tc = topk_overlap(target[ev], pa[ev]), topk_overlap(target[ev], pc[ev])
        acst_s.append(sa); cons_s.append(sc); acst_r.append(ra); cons_r.append(rc); acst_t.append(ta); cons_t.append(tc)
        folds[ASSAYS[heldout]] = {
            "chosen": {"kind": expert.kind, "parameter": expert.parameter},
            "inner_ranking": inner,
            "calibration_mutations": [key_json(keys[i]) for i in cal],
            "n_calibration": int(len(cal)), "n_evaluation": int(len(ev)),
            "ACST": {"spearman": sa, "centered_rmse": ra, "top50_overlap": ta},
            "CONSENSUS": {"spearman": sc, "centered_rmse": rc, "top50_overlap": tc},
        }

    a = np.asarray(acst_s); c = np.asarray(cons_s); d = a - c
    rng = np.random.default_rng(SEED)
    bs_a = bootstrap(a, rng); bs_c = bootstrap(c, rng); bs_d = bootstrap(d, rng)
    wins = int(np.sum(a > c))
    passed = bool(bs_a["ci95"][0] > 0 and bs_d["ci95"][0] > 0 and wins >= 4)
    out = {
        "schema_version": 1,
        "analysis": "V28 KRAS ACST independent replication",
        "status": "V28_KRAS_ACST_REPLICATION_PASS" if passed else "V28_KRAS_ACST_REPLICATION_FAIL",
        "passed": passed,
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"sha256": actual_hash, "table": "Weng Supplementary Table 4", "value_column": "source-author inverse-variance overlap-combined nor_fitness"},
        "cohort": {"partners": list(ASSAYS), "n_partners": 6, "n_common_single_mutations": len(keys),
                   "n_positions": len({k[0] for k in keys}), "calibration_per_partner": CALIBRATION_BUDGET,
                   "evaluation_per_partner": EXPECTED_COMMON - CALIBRATION_BUDGET},
        "macro": {
            "ACST": {"spearman": float(a.mean()), "centered_rmse": float(np.mean(acst_r)), "top50_overlap": float(np.mean(acst_t))},
            "CONSENSUS": {"spearman": float(c.mean()), "centered_rmse": float(np.mean(cons_r)), "top50_overlap": float(np.mean(cons_t))},
            "ACST_minus_CONSENSUS_spearman": float(d.mean()),
        },
        "bootstrap": {"ACST": bs_a, "CONSENSUS": bs_c, "ACST_minus_CONSENSUS": bs_d},
        "targets_ACST_beats_CONSENSUS": wins,
        "criteria": {
            "ACST_positive_lower_gt_0": bool(bs_a["ci95"][0] > 0),
            "ACST_minus_CONSENSUS_lower_gt_0": bool(bs_d["ci95"][0] > 0),
            "ACST_beats_consensus_at_least_4_of_6": bool(wins >= 4),
            "exactly_19_calibration_each": True,
            "zero_calibration_evaluation_overlap": True,
            "source_and_cohort_invariants": True,
            "protected_holdout_sealed": True,
        },
        "folds": folds,
    }
    dest = Path(args.output); dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": out["status"], "macro": out["macro"], "bootstrap": out["bootstrap"], "wins": wins,
                      "chosen": {k: v["chosen"] for k, v in folds.items()}}, sort_keys=True))


if __name__ == "__main__":
    main()
