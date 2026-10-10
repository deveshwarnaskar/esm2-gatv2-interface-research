#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
V29_PATH = HERE / "run_v29_pard3_pare3_acst_replication.py"
spec = importlib.util.spec_from_file_location("v29pard3", V29_PATH)
v29 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v29)
v = v29.v

MODEL_ID = "esm2_t6_8M_UR50D"
REP_LAYER = 6
RIDGE_LAMBDAS = (10.0, 100.0, 1000.0)
SOFTMAX_TAUS = (0.1, 1.0, 10.0, 100.0)
BETAS = (0.25, 0.5, 1.0, 2.0, 4.0)
EXPECTED_V29_RESULT = ROOT / "results/v29_pard3_pare3_acst_replication_20261010/result.json"
PREFLIGHT = ROOT / "results/v38_eact_pard3_20261010/preflight.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_wt_sequence(source_repo: Path) -> str:
    text = (source_repo / "src/constants.py").read_text()
    m = re.search(r'WT_PARD_DNA_AA\s*=\s*["\']([^"\']+)["\']', text)
    if not m:
        raise RuntimeError("WT_PARD_DNA_AA not found")
    return m.group(1).rstrip("*")


def build_context_sequences(wt: str) -> dict[str, str]:
    out = {}
    for label in v29.CONTEXTS:
        m = re.fullmatch(r"([A-Z])([0-9]+)([A-Z])", label)
        if not m:
            raise RuntimeError(f"bad context label: {label}")
        old, pos_s, new = m.groups()
        pos = int(pos_s)
        if not 1 <= pos <= len(wt):
            raise RuntimeError(f"context position out of range: {label}")
        if wt[pos - 1] != old:
            raise RuntimeError(f"WT mismatch for {label}: sequence has {wt[pos - 1]}")
        out[label] = wt[: pos - 1] + new + wt[pos:]
    return out


def _unit(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    n = float(np.linalg.norm(x))
    if not math.isfinite(n) or n <= 1e-12:
        raise RuntimeError("degenerate ESM displacement descriptor")
    return x / n


def build_esm_descriptors(source_repo: Path, expected_checkpoint_sha256: str) -> np.ndarray:
    import torch
    import esm

    ckpt = Path(torch.hub.get_dir()) / "checkpoints" / f"{MODEL_ID}.pt"
    if not ckpt.exists() or sha256(ckpt) != expected_checkpoint_sha256:
        raise RuntimeError("ESM checkpoint integrity mismatch")

    wt = load_wt_sequence(source_repo)
    seqs = build_context_sequences(wt)
    model, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()
    batch_converter = alphabet.get_batch_converter()
    rows = [("WT", wt)] + [(name, seqs[name]) for name in v29.CONTEXTS]
    _, _, tokens = batch_converter(rows)
    with torch.no_grad():
        result = model(tokens, repr_layers=[REP_LAYER], return_contacts=False)
    reps = result["representations"][REP_LAYER].detach().cpu().numpy()
    wt_rep = reps[0, 1 : len(wt) + 1]
    wt_mean = wt_rep.mean(axis=0)

    descriptors = []
    for i, label in enumerate(v29.CONTEXTS, start=1):
        pos = int(label[1:-1])
        rep = reps[i, 1 : len(wt) + 1]
        local_delta = rep[pos - 1] - wt_rep[pos - 1]
        global_delta = rep.mean(axis=0) - wt_mean
        d = np.concatenate([_unit(local_delta), _unit(global_delta)])
        descriptors.append(_unit(d))
    desc = np.asarray(descriptors, dtype=np.float64)
    if desc.shape[0] != v29.EXPECTED_CONTEXTS or not np.isfinite(desc).all():
        raise RuntimeError("invalid ESM descriptor matrix")
    return desc


def cosine_distances(target_idx: int, source_indices: list[int], descriptors: np.ndarray) -> np.ndarray:
    t = descriptors[target_idx]
    s = descriptors[source_indices]
    d = 1.0 - s @ t
    return np.clip(d, 0.0, 2.0)


def centered_components(source: np.ndarray, target_calibration: np.ndarray, calibration: np.ndarray):
    source = np.asarray(source, dtype=np.float64)
    target_calibration = np.asarray(target_calibration, dtype=np.float64)
    calibration = np.asarray(calibration, dtype=np.int64)
    target_mean = float(target_calibration.mean())
    source_means = source[:, calibration].mean(axis=1)
    source_centered = source - source_means[:, None]
    x = source_centered[:, calibration].T
    y = target_calibration - target_mean
    return target_mean, source_centered, x, y


def ridge_penalties(lam: float, beta: float, distances: np.ndarray) -> np.ndarray:
    return float(lam) * np.exp(float(beta) * np.asarray(distances, dtype=np.float64))


def predict_esm_ridge(source: np.ndarray, target_calibration: np.ndarray, calibration: np.ndarray, distances: np.ndarray, lam: float, beta: float) -> np.ndarray:
    target_mean, source_centered, x, y = centered_components(source, target_calibration, calibration)
    penalties = ridge_penalties(lam, beta, distances)
    gram = x.T @ x + np.diag(penalties)
    coef = np.linalg.solve(gram, x.T @ y)
    return target_mean + coef @ source_centered


def predict_esm_softmax(source: np.ndarray, target_calibration: np.ndarray, calibration: np.ndarray, distances: np.ndarray, tau: float, beta: float) -> np.ndarray:
    target_mean, source_centered, x, y = centered_components(source, target_calibration, calibration)
    mse = np.mean((x.T - y[None, :]) ** 2, axis=1)
    logits = -mse / float(tau) - float(beta) * np.asarray(distances, dtype=np.float64)
    logits -= logits.max()
    weights = np.exp(logits)
    weights /= weights.sum()
    return target_mean + weights @ source_centered


def candidate_family():
    out = []
    for expert in v.default_experts():
        out.append({"kind": "BASE", "expert_kind": expert.kind, "parameter": expert.parameter, "sequence_aware": False})
    for lam in RIDGE_LAMBDAS:
        for beta in BETAS:
            out.append({"kind": "ESM_RIDGE", "lambda": lam, "beta": beta, "sequence_aware": True})
    for tau in SOFTMAX_TAUS:
        for beta in BETAS:
            out.append({"kind": "ESM_SOFTMAX", "tau": tau, "beta": beta, "sequence_aware": True})
    return out


def candidate_public(cand: dict) -> dict:
    return dict(cand)


def predict_candidate(cand: dict, profiles: np.ndarray, target_idx: int, source_indices: list[int], calibration: np.ndarray, descriptors: np.ndarray) -> np.ndarray:
    source = profiles[source_indices]
    target = profiles[target_idx]
    if cand["kind"] == "BASE":
        expert = v.TransferExpert(cand["expert_kind"], cand["parameter"])
        return v.predict_profile(source, target[calibration], calibration, expert)
    distances = cosine_distances(target_idx, source_indices, descriptors)
    if cand["kind"] == "ESM_RIDGE":
        return predict_esm_ridge(source, target[calibration], calibration, distances, cand["lambda"], cand["beta"])
    if cand["kind"] == "ESM_SOFTMAX":
        return predict_esm_softmax(source, target[calibration], calibration, distances, cand["tau"], cand["beta"])
    raise ValueError(cand["kind"])


def choose_candidate(profiles: np.ndarray, train_indices: list[int], descriptors: np.ndarray):
    candidates = candidate_family()
    scores = [[] for _ in candidates]
    for pseudo in train_indices:
        src_idx = [i for i in train_indices if i != pseudo]
        src = profiles[src_idx]
        cal = v.variance_probes(src, v29.CALIBRATION_BUDGET)
        ev = v.complement(profiles.shape[1], cal)
        target = profiles[pseudo]
        for j, cand in enumerate(candidates):
            pred = predict_candidate(cand, profiles, pseudo, src_idx, cal, descriptors)
            scores[j].append(v.spearman(target[ev], pred[ev]))
    macro = np.asarray([np.mean(s) for s in scores], dtype=np.float64)
    best = int(np.argmax(macro))
    ranking = [{**candidate_public(candidates[i]), "inner_macro_spearman": float(macro[i])} for i in range(len(candidates))]
    ranking.sort(key=lambda x: -x["inner_macro_spearman"])
    return candidates[best], ranking


def write_result_doc(path: Path, out: dict):
    m = out["macro"]
    b = out["bootstrap"]
    c = out["criteria"]
    lines = [
        "# V38 ESM2-Anchored Calibrated Transfer on ParE3/ParD3 — result — 2026-10-10", "",
        f"**FINAL STATUS: `{out['status']}`. Novelty claim: NONE. Protected original final holdout remained SEALED.**", "",
        "## Frozen primary result", "| metric | EACT | exact V29 ACST |", "|---|---:|---:|",
        f"| macro Spearman | **{m['EACT']['spearman']:.6f}** | {m['ACST']['spearman']:.6f} |",
        f"| centered RMSE | {m['EACT']['centered_rmse']:.6f} | {m['ACST']['centered_rmse']:.6f} |",
        f"| top-50 overlap | {m['EACT']['top50_overlap']:.6f} | {m['ACST']['top50_overlap']:.6f} |", "",
        f"Paired EACT - ACST Spearman: **{m['EACT_minus_ACST_spearman']:+.6f}**.",
        f"95% held-out-background bootstrap CI: **[{b['EACT_minus_ACST']['ci95'][0]:+.6f}, {b['EACT_minus_ACST']['ci95'][1]:+.6f}]**.",
        f"EACT beat ACST on **{out['contexts_EACT_beats_ACST']}/36** backgrounds.",
        f"Sequence-aware expert selected on **{out['sequence_aware_selected']}/36** backgrounds.", "", "## Frozen gate",
    ]
    for k, val in c.items():
        lines.append(f"- {k}: **{'PASS' if val else 'FAIL'}**")
    lines += ["", "## Interpretation", out["decision"], "", "No post-score retuning was performed. Raw result: `results/v38_eact_pard3_20261010/result.json`.", ""]
    path.write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-repo", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--result-doc", required=True)
    args = ap.parse_args()
    source_repo = Path(args.source_repo)
    keys, profiles = v29.load_matrix(source_repo)
    preflight = json.loads(PREFLIGHT.read_text())
    if preflight["model_id"] != MODEL_ID or preflight["representation_layer"] != REP_LAYER:
        raise RuntimeError("frozen ESM preflight mismatch")
    if v29.source_head(source_repo) != preflight["source_commit"]:
        raise RuntimeError("source commit mismatch")
    wt = load_wt_sequence(source_repo)
    if hashlib.sha256(wt.encode()).hexdigest() != preflight["wt_sequence_sha256"]:
        raise RuntimeError("WT sequence integrity mismatch")
    descriptors = build_esm_descriptors(source_repo, preflight["checkpoint_sha256"])
    prior = json.loads(EXPECTED_V29_RESULT.read_text())
    eact_s=[]; acst_s=[]; eact_r=[]; acst_r=[]; eact_t=[]; acst_t=[]; folds={}; seq_selected=0; baseline_diffs=[]
    for held in range(v29.EXPECTED_CONTEXTS):
        train_idx=[i for i in range(v29.EXPECTED_CONTEXTS) if i != held]
        source=profiles[train_idx]
        target=profiles[held]
        base_expert, base_inner = v.choose_expert(source)
        calibration=v.variance_probes(source, v29.CALIBRATION_BUDGET)
        evaluation=v.complement(v29.EXPECTED_COMMON_CANONICAL, calibration)
        if len(calibration)!=19 or len(evaluation)!=1912:
            raise RuntimeError("access-size invariant failed")
        if set(calibration.tolist()) & set(evaluation.tolist()):
            raise RuntimeError("calibration/evaluation overlap")
        pred_acst=v.predict_profile(source,target[calibration],calibration,base_expert)
        chosen, inner_ranking=choose_candidate(profiles,train_idx,descriptors)
        pred_eact=predict_candidate(chosen,profiles,held,train_idx,calibration,descriptors)
        sa=v.spearman(target[evaluation],pred_acst[evaluation]); se=v.spearman(target[evaluation],pred_eact[evaluation])
        ra=v.centered_rmse(target[evaluation],pred_acst[evaluation]); re_=v.centered_rmse(target[evaluation],pred_eact[evaluation])
        ta=v.topk_overlap(target[evaluation],pred_acst[evaluation],50); te=v.topk_overlap(target[evaluation],pred_eact[evaluation],50)
        eact_s.append(se); acst_s.append(sa); eact_r.append(re_); acst_r.append(ra); eact_t.append(te); acst_t.append(ta)
        seq_selected += int(bool(chosen["sequence_aware"]))
        context=v29.CONTEXTS[held]
        expected_sa=float(prior["folds"][context]["ACST"]["spearman"])
        baseline_diffs.append(abs(sa-expected_sa))
        folds[context]={"chosen_EACT":candidate_public(chosen),"inner_ranking":inner_ranking,"chosen_ACST":{"kind":base_expert.kind,"parameter":base_expert.parameter},"ACST_inner_ranking":base_inner,"calibration_mutations":[v29.key_json(keys[i]) for i in calibration],"n_calibration":19,"n_evaluation":1912,"EACT":{"spearman":se,"centered_rmse":re_,"top50_overlap":te},"ACST":{"spearman":sa,"centered_rmse":ra,"top50_overlap":ta}}
    e=np.asarray(eact_s,dtype=np.float64); a=np.asarray(acst_s,dtype=np.float64); d=e-a
    rng=np.random.default_rng(v.SEED); be=v.bootstrap(e,rng); ba=v.bootstrap(a,rng); bd=v.bootstrap(d,rng)
    for z in (be,ba,bd):
        z["unit"]="held_out_background"
    wins=int(np.sum(e>a)); exact_repro=bool(max(baseline_diffs)<=1e-12)
    criteria={"EACT_positive_lower_gt_0":bool(be["ci95"][0]>0),"EACT_minus_ACST_lower_gt_0":bool(bd["ci95"][0]>0),"EACT_beats_ACST_at_least_22_of_36":bool(wins>=22),"sequence_aware_selected_at_least_18_of_36":bool(seq_selected>=18),"exact_V29_ACST_per_context_reproduction":exact_repro,"exactly_19_calibration_each":True,"exactly_1912_evaluation_each":True,"zero_calibration_evaluation_overlap":True,"source_and_ESM_checkpoint_integrity":True,"protected_holdout_sealed":True}
    passed=all(criteria.values())
    decision="V38 is a strict independent-system PASS: frozen ESM-2 context information adds reproducible predictive value beyond matched ACST." if passed else "V38 is a formal FAIL under the frozen strict upgrade gate. Preserve the result and do not retune this ParD3 checkpoint."
    out={"schema_version":1,"analysis":"V38 ESM2-Anchored Calibrated Transfer on ParE3/ParD3","status":"V38_EACT_PARDE3_STRICT_PASS" if passed else "V38_EACT_PARDE3_STRICT_FAIL","passed":passed,"novelty_claim":"NONE","protected_holdout_opened":False,"source":prior["source"],"esm":preflight,"descriptor":"concat(unit(local mutant-WT final-layer displacement), unit(global-mean mutant-WT final-layer displacement)); unit; cosine distance","cohort":prior["cohort"],"macro":{"EACT":{"spearman":float(e.mean()),"centered_rmse":float(np.mean(eact_r)),"top50_overlap":float(np.mean(eact_t))},"ACST":{"spearman":float(a.mean()),"centered_rmse":float(np.mean(acst_r)),"top50_overlap":float(np.mean(acst_t))},"EACT_minus_ACST_spearman":float(d.mean())},"bootstrap":{"EACT":be,"ACST":ba,"EACT_minus_ACST":bd},"contexts_EACT_beats_ACST":wins,"sequence_aware_selected":seq_selected,"max_abs_V29_ACST_spearman_reproduction_error":float(max(baseline_diffs)),"criteria":criteria,"decision":decision,"folds":folds}
    dest=Path(args.output); dest.parent.mkdir(parents=True,exist_ok=True); dest.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    write_result_doc(Path(args.result_doc),out)
    print(json.dumps({"status":out["status"],"macro":out["macro"],"bootstrap":out["bootstrap"],"wins":wins,"sequence_aware_selected":seq_selected,"max_baseline_repro_error":out["max_abs_V29_ACST_spearman_reproduction_error"]},sort_keys=True))


if __name__ == "__main__":
    main()
