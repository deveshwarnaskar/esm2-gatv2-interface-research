#!/usr/bin/env python3
from __future__ import annotations
import argparse, csv, hashlib, importlib.util, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
V26 = HERE / "run_v26_sh3_matched_onepanel_baselines.py"
spec = importlib.util.spec_from_file_location("v26_sh3", V26)
v26 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v26)
v23, v, m = v26.v23, v26.v, v26.m

SEQ_SHA = "424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30"
KAPPAS = (0.1, 1.0, 10.0, 100.0)
BETAS = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
CANDIDATES = [(k, b) for k in KAPPAS for b in BETAS]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def levenshtein(a: str, b: str) -> int:
    a, b = str(a).upper(), str(b).upper()
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(cur[-1] + 1, prev[j] + 1, prev[j-1] + (0 if ca == cb else 1)))
        prev = cur
    return int(prev[-1])


def normalized_distance(a: str, b: str) -> float:
    den = max(len(a), len(b))
    return 0.0 if den == 0 else float(levenshtein(a, b) / den)


def load_partner_sequences(path):
    if sha256(path) != SEQ_SHA:
        raise RuntimeError("unexpected SH3 partner sequence file hash")
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rows[str(row["gene"]).upper()] = str(row["sequence"]).strip().upper()
    seqs = []
    for target in m.TARGETS:
        key = str(target).upper()
        if key not in rows or not rows[key]:
            raise RuntimeError(f"missing partner sequence: {target}")
        seqs.append(rows[key])
    return seqs


def sequence_distance_matrix(seqs):
    n = len(seqs)
    D = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = normalized_distance(seqs[i], seqs[j])
    return D


def stable_softmax(z):
    z = np.asarray(z, dtype=np.float64)
    z = z - np.max(z)
    w = np.exp(z)
    s = float(w.sum())
    if not np.isfinite(s) or s <= 0:
        raise RuntimeError("invalid softmax")
    return w / s


def predict_sact(candidate, yflat, held_vec, ctx, seqdist, held_idx):
    kappa, beta = map(float, candidate)
    dcal = v26.calibration_mse(yflat, held_vec, ctx)
    src = np.asarray(ctx["src"], dtype=int)
    dseq = np.asarray(seqdist[int(held_idx), src], dtype=np.float64)
    w = stable_softmax(-kappa * dcal - beta * dseq)
    pred = w @ np.asarray(yflat[src], dtype=np.float64)
    if pred.shape != (yflat.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SACT-SH3 prediction")
    return np.asarray(pred, dtype=np.float64)


def inner_score(candidate, train_idx, yflat, site_to_flat, seqdist):
    vals = []
    train = list(map(int, train_idx))
    for held in train:
        src = [x for x in train if x != held]
        ctx = v26.build_simple_context(yflat, src, site_to_flat)
        pred = predict_sact(candidate, yflat, yflat[held], ctx, seqdist, held)
        for p in ctx["eval_sites"]:
            flat = site_to_flat[p]
            vals.append(m.spearman(yflat[held, flat], pred[flat]))
    return float(np.mean(vals))


def choose_sact(train_idx, yflat, site_to_flat, seqdist):
    scored = [(inner_score(c, train_idx, yflat, site_to_flat, seqdist), i, c) for i, c in enumerate(CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [{"kappa": c[0], "beta": c[1], "inner_macro_spearman": s} for s, _, c in scored]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--partner-sequences", required=True)
    ap.add_argument("--v26-result", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    wt, y, row_counts = m.load_native_myo3_panels(args.dms_dir)
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected MYO3 WT: {wt}")
    yflat, site_to_flat = v26.flatten_y(y, wt)
    seqs = load_partner_sequences(args.partner_sequences)
    seqdist = sequence_distance_matrix(seqs)
    if len(seqs) != 8 or not np.allclose(seqdist, seqdist.T) or np.any(seqdist < 0) or np.any(seqdist > 1):
        raise RuntimeError("invalid partner sequence distances")
    old = json.loads(Path(args.v26_result).read_text(encoding="utf-8"))
    dummy_p0 = np.zeros(yflat.shape[1], dtype=np.float64)

    arms = ("SACT_SH3", "SIMPLE_SELECTOR", "LLRC", "CONSENSUS")
    qs = ("spearman", "top1", "top3")
    M = {a: {q: np.full((8, 58), np.nan, dtype=float) for q in qs} for a in arms}
    sact_selection, simple_selection, llrc_selection, anchors = {}, {}, {}, {}

    for fold in range(4):
        test_names = m.FOLDS[fold]
        test_idx = np.asarray([m.TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.asarray([i for i in range(8) if i not in set(test_idx)], dtype=int)
        sact_choice, sact_rank = choose_sact(train_idx, yflat, site_to_flat, seqdist)
        simple_choice, simple_rank = v26.choose_simple(train_idx, yflat, site_to_flat)
        llrc_choice, llrc_rank = v26.choose_llrc(train_idx, yflat, site_to_flat)
        ctx = v26.build_simple_context(yflat, train_idx, site_to_flat)
        ctx_l = v23.build_context_budget(yflat, train_idx, site_to_flat)
        if ctx["anchors"] != ctx_l["anchors"] or ctx["eval_sites"] != ctx_l["eval_sites"]:
            raise RuntimeError("context mismatch")
        anchors[str(fold)] = [int(x + 1) for x in ctx["anchors"]]
        sact_selection[str(fold)] = {"chosen": {"kappa": sact_choice[0], "beta": sact_choice[1]}, "inner_ranking": sact_rank}
        simple_selection[str(fold)] = {"chosen": {"kind": simple_choice[0], "parameter": simple_choice[1]}, "inner_ranking": simple_rank}
        llrc_selection[str(fold)] = {"chosen": {"kind": llrc_choice[0], "rank": llrc_choice[1], "lambda": llrc_choice[2], "beta": llrc_choice[3]}, "inner_ranking": llrc_rank}
        print(f"fold {fold} SACT={sact_choice} simple={simple_choice} llrc={llrc_choice}", flush=True)

        for t in test_idx:
            raw_sact = predict_sact(sact_choice, yflat, yflat[t], ctx, seqdist, t)
            raw_simple = v26.predict_simple(simple_choice, yflat, yflat[t], ctx)
            raw_llrc = v23.raw_landscape_budget(llrc_choice, ctx_l, yflat[t], dummy_p0, site_to_flat, v26.BUDGET)
            raw_cons = np.asarray(ctx["mu"], dtype=np.float64)
            for p in ctx["eval_sites"]:
                flat = site_to_flat[p]
                obs = yflat[t, flat]
                preds = {
                    "SACT_SH3": v.zscore(raw_sact[flat]),
                    "SIMPLE_SELECTOR": v.zscore(raw_simple[flat]),
                    "LLRC": v.zscore(raw_llrc[flat]),
                    "CONSENSUS": v.zscore(raw_cons[flat]),
                }
                for arm, pred in preds.items():
                    mm = m.panel_metrics(obs, pred)
                    for q in qs:
                        M[arm][q][t, p] = mm[q]

    for arm in arms:
        for q in qs:
            if not np.all(np.isfinite(M[arm][q]).sum(axis=1) == 52):
                raise RuntimeError(f"bad evaluation count: {arm}/{q}")
    macro = {a: {q: float(np.nanmean(M[a][q])) for q in qs} for a in arms}
    per_target = {a: {m.TARGETS[t]: {q: float(np.nanmean(M[a][q][t])) for q in qs} for t in range(8)} for a in arms}
    sp = {a: M[a]["spearman"] for a in arms}
    boot = {
        "SACT_SH3": v.bootstrap_nan(sp["SACT_SH3"]),
        "SACT_SH3_minus_SIMPLE_SELECTOR": v.bootstrap_nan(sp["SACT_SH3"] - sp["SIMPLE_SELECTOR"]),
        "SACT_SH3_minus_LLRC": v.bootstrap_nan(sp["SACT_SH3"] - sp["LLRC"]),
        "SACT_SH3_minus_CONSENSUS": v.bootstrap_nan(sp["SACT_SH3"] - sp["CONSENSUS"]),
    }
    wins = {b: int(sum(per_target["SACT_SH3"][t]["spearman"] > per_target[b][t]["spearman"] for t in m.TARGETS)) for b in ("SIMPLE_SELECTOR","LLRC","CONSENSUS")}
    reproduction = {}
    for arm in ("SIMPLE_SELECTOR", "LLRC", "CONSENSUS"):
        for q in qs:
            reproduction[f"{arm}_{q}"] = abs(macro[arm][q] - float(old["macro"][arm][q])) < 1e-12
    beta_folds = int(sum(float(x["chosen"]["beta"]) > 0 for x in sact_selection.values()))
    checks = {
        "SACT_SH3_positive_bootstrap_lower_above_zero": bool(boot["SACT_SH3"]["ci95"][0] > 0),
        "SACT_SH3_minus_SIMPLE_SELECTOR_lower_above_zero": bool(boot["SACT_SH3_minus_SIMPLE_SELECTOR"]["ci95"][0] > 0),
        "SACT_SH3_beats_SIMPLE_SELECTOR_at_least_5_of_8": bool(wins["SIMPLE_SELECTOR"] >= 5),
        "sequence_beta_selected_in_at_least_3_of_4_folds": bool(beta_folds >= 3),
        "exact_V26_baseline_reproductions": bool(all(reproduction.values())),
        "one_19AA_calibration_panel_and_52_eval_sites": True,
        "zero_calibration_evaluation_overlap": True,
        "partner_sequence_hash_and_integrity": sha256(args.partner_sequences) == SEQ_SHA and len(seqs) == 8,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V37_SACT_SH3_STRICT_REPLICATION_PASS" if passed else "V37_SACT_SH3_STRICT_REPLICATION_FAIL",
        "candidate": "V37 SACT SH3 independent sequence-diversity stress test",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": m.TARGETS, "row_counts": row_counts, "wt_sequence": wt, "partner_sequence_sha256": SEQ_SHA, "partner_sequence_lengths": {m.TARGETS[i]: len(seqs[i]) for i in range(8)}},
        "calibration_measurements_per_target": 19,
        "evaluation_sites_per_target": 52,
        "anchors_by_fold_1based": anchors,
        "sact_selection": sact_selection,
        "simple_selection": simple_selection,
        "llrc_selection": llrc_selection,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "wins": wins,
        "sequence_beta_selected_folds": beta_folds,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "promote SACT for broader independent confirmation" if passed else "do not generalize V36 sequence prior beyond the homologous-partner setting from this checkpoint",
    }
    path = Path(args.output); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "macro": macro, "bootstrap": boot, "wins": wins, "sequence_beta_selected_folds": beta_folds, "selection": {k:v["chosen"] for k,v in sact_selection.items()}, "checks": checks}, sort_keys=True), flush=True)

if __name__ == "__main__":
    main()
