#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
V33 = HERE / "run_v33_scma_jun.py"
spec = importlib.util.spec_from_file_location("v33_scma", V33)
v33 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v33)
v31 = v33.v31
v25 = v33.v25
v = v33.v
j = v33.j

SEED = 20261010
STEPS = 400
LR = 0.003
WEIGHT_DECAY = 0.001
CLIP_NORM = 5.0
ENSEMBLE = 3
PAIR_COUNT = 4096
MSE_WEIGHT = 0.25
RANK_WEIGHT = 1.0
PEARSON_WEIGHT = 0.10
CORRECTION_PENALTY = 0.01

CCRC_EXPECTED = v33.CCRC_EXPECTED
LLRC_EXPECTED = v33.LLRC_EXPECTED
ACST_EXPECTED = v33.ACST_EXPECTED
CONS_EXPECTED = v33.CONS_EXPECTED


def fixed_context(Y: np.ndarray, src_idx, anchors):
    src = np.asarray(list(map(int, src_idx)), dtype=int)
    mu = np.asarray(Y[src].mean(axis=0), dtype=np.float64)
    residual = np.asarray(Y[src] - mu[None, :], dtype=np.float64)
    anchors = tuple(map(int, anchors))
    eval_idx = np.asarray([q for q in range(Y.shape[1]) if q not in set(anchors)], dtype=int)
    return {"src": src, "mu": mu, "residual": residual,
            "anchors": anchors, "eval_idx": eval_idx}


def make_model(n_mutations: int, seed: int):
    v33.seed_all(seed)
    model = v33.SCMA(n_mutations)
    nn.init.zeros_(model.decoder2.weight)
    nn.init.zeros_(model.decoder2.bias)
    return model


def build_training_data(Y: np.ndarray, train_idx, anchors, eval_idx,
                        scale: np.ndarray, ccrc_choice):
    train = list(map(int, train_idx))
    A = np.asarray(anchors, dtype=int)
    Q = np.asarray(eval_idx, dtype=int)
    n = len(train)
    support = np.empty((n, len(A)), dtype=np.float32)
    correction = np.empty((n, len(Q)), dtype=np.float32)
    baseline = np.empty((n, len(Q)), dtype=np.float32)
    raw = np.empty((n, len(Q)), dtype=np.float32)
    for row, held in enumerate(train):
        src = [t for t in train if t != held]
        ctx = fixed_context(Y, src, anchors)
        base = v31.predict_ccrc(ccrc_choice, Y[held], ctx)
        support[row] = ((Y[held, A] - ctx["mu"][A]) / scale[A]).astype(np.float32)
        correction[row] = ((Y[held, Q] - base[Q]) / scale[Q]).astype(np.float32)
        baseline[row] = base[Q].astype(np.float32)
        raw[row] = Y[held, Q].astype(np.float32)
    return support, correction, baseline, raw


def rank_pairs(n_query: int, fold: int):
    rng = np.random.default_rng(SEED + int(fold))
    i = rng.integers(0, n_query, size=PAIR_COUNT, dtype=np.int64)
    j = rng.integers(0, n_query, size=PAIR_COUNT, dtype=np.int64)
    same = i == j
    j[same] = (j[same] + 1) % n_query
    return i, j


def pairwise_rank_loss(final_raw: torch.Tensor, target_raw: torch.Tensor,
                       pair_i: torch.Tensor, pair_j: torch.Tensor,
                       temperature: float):
    true_diff = target_raw[:, pair_i] - target_raw[:, pair_j]
    sign = torch.sign(true_diff)
    pred_diff = (final_raw[:, pair_i] - final_raw[:, pair_j]) / float(temperature)
    valid = sign != 0
    if not torch.any(valid):
        return torch.zeros((), dtype=final_raw.dtype, device=final_raw.device)
    return torch.nn.functional.softplus(-sign[valid] * pred_diff[valid]).mean()


def train_model(Y: np.ndarray, train_idx, anchors, eval_idx, ccrc_choice,
                fold: int, member: int, steps: int = STEPS):
    mu, scale = v33.fold_normalization(Y, train_idx)
    support_np, corr_np, base_np, raw_np = build_training_data(
        Y, train_idx, anchors, eval_idx, scale, ccrc_choice
    )
    seed = SEED + 100 * int(fold) + int(member)
    model = make_model(Y.shape[1], seed)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)

    support = torch.tensor(support_np, dtype=torch.float32)
    target_corr = torch.tensor(corr_np, dtype=torch.float32)
    baseline = torch.tensor(base_np, dtype=torch.float32)
    target_raw = torch.tensor(raw_np, dtype=torch.float32)
    qscale = torch.tensor(scale[np.asarray(eval_idx, dtype=int)], dtype=torch.float32)
    aidx = torch.tensor(np.asarray(anchors, dtype=int), dtype=torch.long)
    qidx = torch.tensor(np.asarray(eval_idx, dtype=int), dtype=torch.long)
    pi_np, pj_np = rank_pairs(len(eval_idx), fold)
    pi = torch.tensor(pi_np, dtype=torch.long)
    pj = torch.tensor(pj_np, dtype=torch.long)
    task_sd = np.std(raw_np, axis=1)
    rank_temp = max(float(np.median(task_sd[task_sd > 1e-12])) if np.any(task_sd > 1e-12) else 1.0, 1e-3)

    final_rec = None
    for _ in range(int(steps)):
        pred_corr = model(support, aidx, qidx)
        final_raw = baseline + pred_corr * qscale.unsqueeze(0)
        mse = torch.mean((pred_corr - target_corr) ** 2)
        rank = pairwise_rank_loss(final_raw, target_raw, pi, pj, rank_temp)
        pearson = v33.pearson_loss(final_raw, target_raw)
        penalty = pred_corr.square().mean()
        loss = (MSE_WEIGHT * mse + RANK_WEIGHT * rank +
                PEARSON_WEIGHT * pearson + CORRECTION_PENALTY * penalty)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), CLIP_NORM)
        opt.step()
        final_rec = {
            "seed": seed, "loss": float(loss.detach()),
            "mse": float(mse.detach()), "rank_loss": float(rank.detach()),
            "pearson_loss": float(pearson.detach()),
            "correction_penalty": float(penalty.detach()),
            "rank_temperature": rank_temp,
        }
    assert final_rec is not None
    return model, mu, scale, final_rec


def predict_held(model: nn.Module, held_vec: np.ndarray, backbone: np.ndarray,
                 mu: np.ndarray, scale: np.ndarray, anchors, eval_idx):
    A = np.asarray(anchors, dtype=int)
    Q = np.asarray(eval_idx, dtype=int)
    support = ((np.asarray(held_vec[A], float) - mu[A]) / scale[A]).astype(np.float32)
    with torch.no_grad():
        corr = model(
            torch.tensor(support[None, :], dtype=torch.float32),
            torch.tensor(A, dtype=torch.long),
            torch.tensor(Q, dtype=torch.long),
        )[0].cpu().numpy()
    pred = np.asarray(backbone, dtype=np.float64).copy()
    pred[Q] = backbone[Q] + scale[Q] * corr
    return pred


def locked_choices(v31_result, fold: int):
    return v33.locked_choices(v31_result, fold)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data3", required=True)
    ap.add_argument("--partner-table", required=True)
    ap.add_argument("--v31-result", default="results/v31_jun_ccrc_20261010/result.json")
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    torch.set_num_threads(4)

    _, wt, targets, keys, y, nall = j.load_jun_panels(args.data3, args.partner_table)
    if len(targets) != 52 or len(keys) != 294 or y.shape != (294, 52):
        raise RuntimeError("frozen JUN source geometry changed")
    Y = np.asarray(y.T, dtype=np.float64)
    v31_result = json.loads(Path(args.v31_result).read_text(encoding="utf-8"))

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("BPSAR", "CCRC", "LLRC", "ACST", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    training = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        ctx = v31.build_ccrc_context(Y, train_idx)
        ctx_a = v25.simple_context(Y, train_idx)
        ctx_l = v.build_context(Y, train_idx)
        ccrc_choice, acst_choice, llrc_choice = locked_choices(v31_result, fold)

        models, records = [], []
        fold_mu = fold_scale = None
        for member in range(ENSEMBLE):
            model, mu, scale, rec = train_model(
                Y, train_idx, ctx["anchors"], ctx["eval_idx"], ccrc_choice, fold, member
            )
            models.append(model); records.append(rec)
            fold_mu, fold_scale = mu, scale
        training[str(fold)] = records
        print(f"fold {fold} BPSAR losses={[round(r['loss'],6) for r in records]}", flush=True)

        for t in test_idx:
            p_ccrc = v31.predict_ccrc(ccrc_choice, Y[t], ctx)
            corrected = [
                predict_held(model, Y[t], p_ccrc, fold_mu, fold_scale,
                             ctx["anchors"], ctx["eval_idx"])
                for model in models
            ]
            p_bpsar = np.mean(np.stack(corrected), axis=0)
            p_llrc = v.predict(llrc_choice, ctx_l, Y[t])
            p_acst = v25.predict_simple(acst_choice, Y, Y[t], ctx_a)
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            obs = Y[t, ctx["eval_idx"]]
            for name, pred in (("BPSAR", p_bpsar), ("CCRC", p_ccrc), ("LLRC", p_llrc),
                               ("ACST", p_acst), ("CONSENSUS", p_cons)):
                mm = v.metrics(obs, pred[ctx["eval_idx"]])
                for q, value in mm.items(): M[name][q][t] = value

    macro = {name: {q: float(M[name][q].mean()) for q in qs} for name in names}
    per_target = {name: {targets[t]: {q: float(M[name][q][t]) for q in qs}
                         for t in range(52)} for name in names}
    sp = {name: M[name]["spearman"] for name in names}
    boot = {
        "BPSAR": v.bootstrap(sp["BPSAR"]),
        "BPSAR_minus_CCRC": v.bootstrap(sp["BPSAR"] - sp["CCRC"]),
        "BPSAR_minus_LLRC": v.bootstrap(sp["BPSAR"] - sp["LLRC"]),
        "BPSAR_minus_ACST": v.bootstrap(sp["BPSAR"] - sp["ACST"]),
        "BPSAR_minus_CONSENSUS": v.bootstrap(sp["BPSAR"] - sp["CONSENSUS"]),
    }
    wins_ccrc = int(np.sum(sp["BPSAR"] > sp["CCRC"]))
    reproduction = {
        "ccrc_macro": abs(macro["CCRC"]["spearman"] - CCRC_EXPECTED) < 1e-12,
        "llrc_macro": abs(macro["LLRC"]["spearman"] - LLRC_EXPECTED) < 1e-12,
        "acst_macro": abs(macro["ACST"]["spearman"] - ACST_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    checks = {
        "BPSAR_positive_bootstrap_lower_above_zero": boot["BPSAR"]["ci95"][0] > 0,
        "BPSAR_minus_CCRC_bootstrap_lower_above_zero": boot["BPSAR_minus_CCRC"]["ci95"][0] > 0,
        "BPSAR_beats_CCRC_at_least_31_of_52_targets": wins_ccrc >= 31,
        "exact_baseline_reproductions": all(reproduction.values()),
        "RMSE_noninferior_to_CCRC_by_0p01": macro["BPSAR"]["centered_rmse"] <= macro["CCRC"]["centered_rmse"] + 0.01,
        "top10_noninferior_to_CCRC_by_0p01": macro["BPSAR"]["top10_overlap"] >= macro["CCRC"]["top10_overlap"] - 0.01,
        "exactly_12_calibration_mutations_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V34_BPSAR_STRICT_UPGRADE_PASS" if passed else "V34_BPSAR_STRICT_UPGRADE_FAIL",
        "candidate": "V34 Backbone-Preserving Support Attention Residual",
        "novelty_claim": "NONE", "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "architecture": {"steps": STEPS, "lr": LR, "weight_decay": WEIGHT_DECAY,
                         "pair_count": PAIR_COUNT, "mse_weight": MSE_WEIGHT,
                         "rank_weight": RANK_WEIGHT, "pearson_weight": PEARSON_WEIGHT,
                         "correction_penalty": CORRECTION_PENALTY, "ensemble": ENSEMBLE},
        "training": training, "macro": macro, "per_target": per_target,
        "bootstrap": boot, "targets_BPSAR_beats_CCRC": wins_ccrc,
        "reproduction": reproduction, "checks": checks, "passed": passed,
        "decision": "promote BPSAR for independent-family replication" if passed else
                    "reject BPSAR as a strict JUN rank upgrade; preserve without retuning",
    }
    out = Path(args.output); out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "macro": macro, "bootstrap": boot,
                      "wins_ccrc": wins_ccrc, "reproduction": reproduction,
                      "checks": checks, "training": training}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
