#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import numpy as np

PERMUTATIONS = 5000
BASE_SEED = 20261010
ALPHA = 0.05
AA = "ACDEFGHIKLMNPQRSTVWY"
AAIDX = {a: i for i, a in enumerate(AA)}
DATA_SHA = "05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236"
PARTNER_SHA = "681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da"


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def finite(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except Exception:
        return None


def _col_index(ref: str | None) -> int:
    m = re.match(r"([A-Z]+)", ref or "")
    n = 0
    for ch in (m.group(1) if m else "A"):
        n = n * 26 + ord(ch) - 64
    return n - 1


def iter_xlsx_rows(path: str | Path):
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            for si in root.findall(ns + "si"):
                shared.append("".join(t.text or "" for t in si.iter(ns + "t")))
        sheet = "xl/worksheets/sheet1.xml"
        with z.open(sheet) as fh:
            for _, el in ET.iterparse(fh, events=("end",)):
                if el.tag != ns + "row":
                    continue
                vals = {}
                for c in el.findall(ns + "c"):
                    ci = _col_index(c.get("r"))
                    typ = c.get("t")
                    v = c.find(ns + "v")
                    raw = "" if v is None else (v.text or "")
                    if typ == "s":
                        val = shared[int(raw)] if raw else ""
                    elif typ == "b":
                        val = raw == "1"
                    elif typ == "inlineStr":
                        val = "".join(t.text or "" for t in c.iter(ns + "t"))
                    elif typ == "str":
                        val = raw
                    else:
                        try:
                            val = float(raw) if raw != "" else None
                        except Exception:
                            val = raw
                    vals[ci] = val
                if vals:
                    out = [None] * (max(vals) + 1)
                    for i, value in vals.items():
                        out[i] = value
                    yield out
                el.clear()


def load_partner_table(path: str | Path) -> dict[str, str]:
    data = {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name = (row.get("Name") or "").strip()
            seq = (row.get("aa sequence") or "").strip().upper()
            if name and seq:
                data[name] = seq
    return data


def load_jun_panels(data3: str | Path, partner_table: str | Path):
    # Exact loader logic copied from the frozen V19/V24/V36 lineage, with all
    # neural-model imports deliberately omitted because this gate needs no torch.
    if sha256(data3) != DATA_SHA:
        raise RuntimeError("unexpected JUN workbook hash")
    if sha256(partner_table) != PARTNER_SHA:
        raise RuntimeError("unexpected JUN partner-table hash")
    seqs = load_partner_table(partner_table)
    wt = seqs["JUN"]
    L = len(wt)
    rows = iter(iter_xlsx_rows(data3))
    hdr = list(next(rows))
    ix = {str(x): i for i, x in enumerate(hdr)}
    need = {"aa_seq", "bZ", "STOP", "filt", "fitness"}
    if need - set(ix):
        raise RuntimeError(f"missing columns {sorted(need - set(ix))}")
    panels = defaultdict(dict)
    quantified = set()
    for row in rows:
        if bool(row[ix["filt"]]) or bool(row[ix["STOP"]]):
            continue
        target = str(row[ix["bZ"]] or "").strip()
        enc = str(row[ix["aa_seq"]] or "").strip().upper()
        y = finite(row[ix["fitness"]])
        if not target or target not in seqs or len(enc) < L:
            continue
        quantified.add(target)
        jun = enc[:L]
        dif = [(i + 1, wt[i], jun[i]) for i in range(L) if wt[i] != jun[i]]
        if len(dif) != 1 or y is None:
            continue
        pos, w, m = dif[0]
        if w not in AAIDX or m not in AAIDX or w == m:
            continue
        key = (pos, w, m)
        if target in panels[key] and panels[key][target] != y:
            raise RuntimeError(f"conflict {key} {target}")
        panels[key][target] = y
    targets = sorted(quantified)
    if len(targets) != 52:
        raise RuntimeError(f"expected 52 targets got {len(targets)}")
    complete = []
    for key, data in panels.items():
        if all(t in data and math.isfinite(data[t]) for t in targets):
            complete.append((key, np.array([data[t] for t in targets], np.float32)))
    complete.sort(key=lambda x: x[0])
    if not complete:
        raise RuntimeError("no complete fitness panels")
    keys = [k for k, _ in complete]
    y = np.stack([v for _, v in complete])
    return seqs, wt, targets, keys, y, len(panels)


def levenshtein(a: str, b: str) -> int:
    # Exact V36 implementation.
    a = str(a).upper()
    b = str(b).upper()
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, start=1):
        cur = [i]
        for j, cb in enumerate(b, start=1):
            cur.append(min(cur[-1] + 1, prev[j] + 1, prev[j - 1] + (0 if ca == cb else 1)))
        prev = cur
    return int(prev[-1])


def normalized_sequence_distance(a: str, b: str) -> float:
    den = max(len(a), len(b))
    if den == 0:
        return 0.0
    return float(levenshtein(a, b) / den)


def sequence_distance_matrix(targets, seqs) -> np.ndarray:
    n = len(targets)
    out = np.zeros((n, n), dtype=np.float64)
    for i, ti in enumerate(targets):
        for k in range(i + 1, n):
            d = normalized_sequence_distance(seqs[ti], seqs[targets[k]])
            out[i, k] = out[k, i] = d
    return out


def rankdata(x: np.ndarray) -> np.ndarray:
    a = np.asarray(x)
    order = np.argsort(a, kind="mergesort")
    ranks = np.empty(len(a), dtype=np.float64)
    i = 0
    while i < len(a):
        j = i + 1
        while j < len(a) and a[order[j]] == a[order[i]]:
            j += 1
        ranks[order[i:j]] = 0.5 * ((i + 1) + j)
        i = j
    return ranks


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    ra = rankdata(np.asarray(a, dtype=np.float64))
    rb = rankdata(np.asarray(b, dtype=np.float64))
    ra -= ra.mean()
    rb -= rb.mean()
    den = math.sqrt(float(np.dot(ra, ra) * np.dot(rb, rb)))
    if den <= 0:
        raise RuntimeError("undefined Spearman")
    return float(np.dot(ra, rb) / den)


def landscape_distance(Y: np.ndarray) -> np.ndarray:
    n = Y.shape[0]
    D = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d = 1.0 - spearman(Y[i], Y[j])
            D[i, j] = D[j, i] = d
    return D


def upper(D: np.ndarray) -> np.ndarray:
    return np.asarray(D)[np.triu_indices(D.shape[0], 1)]


def mantel_gate(Dseq: np.ndarray, Dland: np.ndarray, fold: int) -> dict:
    x = upper(Dseq)
    y = upper(Dland)
    rho = spearman(x, y)
    rng = np.random.default_rng(BASE_SEED + int(fold))
    ge = 0
    n = Dseq.shape[0]
    for _ in range(PERMUTATIONS):
        p = rng.permutation(n)
        rp = spearman(upper(Dseq[np.ix_(p, p)]), y)
        ge += int(rp >= rho)
    p_one = (1.0 + ge) / (PERMUTATIONS + 1.0)
    eligible = bool(rho > 0.0 and p_one < ALPHA)
    return {
        "rho": rho,
        "p_one_sided": p_one,
        "permutations": PERMUTATIONS,
        "seed": BASE_SEED + int(fold),
        "eligible": eligible,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hist-root", required=True, help="provenance checkout; not imported")
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    hist = Path(args.hist_root)
    if not (hist / "scripts/experiments/run_v36_sact_jun.py").is_file():
        raise RuntimeError("exact historical V36 provenance checkout missing")

    seqs, wt, targets, keys, y, nall = load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError(f"frozen JUN geometry changed: targets={len(targets)} keys={len(keys)} y={y.shape}")
    if any(len(seqs[t]) not in (61, 62) for t in targets):
        raise RuntimeError("frozen JUN partner sequence lengths changed")

    Y = np.asarray(y.T, dtype=np.float64)
    Dseq_all = sequence_distance_matrix(targets, seqs)
    if Dseq_all.shape != (52, 52) or not np.allclose(Dseq_all, Dseq_all.T, atol=0, rtol=0):
        raise RuntimeError("invalid JUN sequence distance matrix")

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    out_folds = {}
    eligible_count = 0
    for fold in range(6):
        test = set(folds[fold])
        train = np.asarray([i for i in range(52) if i not in test], dtype=int)
        Dseq = Dseq_all[np.ix_(train, train)]
        Dland = landscape_distance(Y[train])
        gate = mantel_gate(Dseq, Dland, fold)
        eligible_count += int(gate["eligible"])
        gate.update({
            "outer_train_count": int(len(train)),
            "outer_test_count": int(len(test)),
            "outer_test_targets": [targets[i] for i in folds[fold]],
        })
        out_folds[str(fold)] = gate
        print(f"fold={fold} rho={gate['rho']:.6f} p={gate['p_one_sided']:.6g} eligible={gate['eligible']}", flush=True)

    result = {
        "schema_version": 1,
        "analysis": "V42 RACT JUN source-only regime gate; no held-out outer outcomes scored",
        "protected_final_holdout_opened": False,
        "historical_v36_provenance_checkout_present": True,
        "source_geometry": {
            "targets": len(targets),
            "complete_mutation_features": len(keys),
            "candidate_mutation_keys_before_complete_filter": int(nall),
            "wt_jun": wt,
        },
        "source_sha256": {"workbook": DATA_SHA, "partner_table": PARTNER_SHA},
        "gate": {
            "distance_sequence": "normalized Levenshtein exact V36 implementation",
            "distance_landscape": "1 - Spearman(full outer-training source landscapes)",
            "statistic": "Spearman upper-triangle Mantel",
            "one_sided_alpha": ALPHA,
            "permutations": PERMUTATIONS,
            "base_seed": BASE_SEED,
        },
        "folds": out_folds,
        "sequence_eligible_folds": eligible_count,
        "jun_requirement_sequence_selected_at_least_4_of_6_still_possible": bool(eligible_count >= 4),
        "decision_if_less_than_4": (
            "V42_R1_OVERALL_FAIL_BY_PREREGISTERED_JUN_SEQUENCE_ACTIVATION_GATE"
            if eligible_count < 4 else
            "CONTINUE_TO_FROZEN_V42_OUTER_SELECTION_AND_SCORING"
        ),
    }
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "sequence_eligible_folds": eligible_count,
        "jun_sequence_activation_requirement_possible": eligible_count >= 4,
        "decision": result["decision_if_less_than_4"],
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
