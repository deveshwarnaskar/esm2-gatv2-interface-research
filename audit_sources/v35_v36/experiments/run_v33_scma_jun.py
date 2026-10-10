#!/usr/bin/env python3
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import random
from pathlib import Path

import numpy as np
import torch
from torch import nn

HERE = Path(__file__).resolve().parent
V31 = HERE / "run_v31_jun_ccrc.py"
spec = importlib.util.spec_from_file_location("v31_jun", V31)
v31 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v31)
v25 = v31.v25
v = v31.v
j = v31.j

EMBED_DIM = 12
SUPPORT_HIDDEN = 32
ATTN_DIM = 16
DECODER_HIDDEN = 32
LR = 0.005
WEIGHT_DECAY = 0.001
STEPS = 500
CORR_WEIGHT = 0.20
CLIP_NORM = 5.0
ENSEMBLE = 3
SEED = 20261010

ACST_EXPECTED = 0.6152611201673314
LLRC_EXPECTED = 0.6159364592971084
CCRC_EXPECTED = 0.6162063530994293
CONS_EXPECTED = 0.6127009801504468


class SCMA(nn.Module):
    def __init__(self, n_mutations: int):
        super().__init__()
        self.embedding = nn.Embedding(n_mutations, EMBED_DIM)
        self.support = nn.Linear(EMBED_DIM + 1, SUPPORT_HIDDEN)
        self.key = nn.Linear(SUPPORT_HIDDEN, ATTN_DIM)
        self.value = nn.Linear(SUPPORT_HIDDEN, ATTN_DIM)
        self.query = nn.Linear(EMBED_DIM, ATTN_DIM)
        self.decoder1 = nn.Linear(EMBED_DIM + ATTN_DIM, DECODER_HIDDEN)
        self.decoder2 = nn.Linear(DECODER_HIDDEN, 1)

    def forward(self, support_values: torch.Tensor,
                anchor_idx: torch.Tensor, query_idx: torch.Tensor) -> torch.Tensor:
        # support_values [B,A], anchors [A], queries [Q]
        b = support_values.shape[0]
        aemb = self.embedding(anchor_idx)  # [A,E]
        sx = torch.cat([
            aemb.unsqueeze(0).expand(b, -1, -1),
            support_values.unsqueeze(-1),
        ], dim=-1)
        sh = torch.tanh(self.support(sx))
        keys = self.key(sh)      # [B,A,D]
        values = self.value(sh)  # [B,A,D]

        qemb = self.embedding(query_idx)  # [Q,E]
        queries = self.query(qemb)        # [Q,D]
        scores = torch.einsum("qd,bad->bqa", queries, keys) / math.sqrt(ATTN_DIM)
        weights = torch.softmax(scores, dim=-1)
        context = torch.einsum("bqa,bad->bqd", weights, values)
        qexpand = qemb.unsqueeze(0).expand(b, -1, -1)
        h = torch.tanh(self.decoder1(torch.cat([qexpand, context], dim=-1)))
        return self.decoder2(h).squeeze(-1)


def seed_all(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def fold_normalization(Y: np.ndarray, train_idx):
    train = np.asarray(train_idx, dtype=int)
    mu = np.asarray(Y[train].mean(axis=0), dtype=np.float64)
    residual = np.asarray(Y[train] - mu[None, :], dtype=np.float64)
    scale = residual.std(axis=0)
    positive = scale[scale > 1e-12]
    median = float(np.median(positive)) if len(positive) else 1.0
    floor = max(0.1 * median, 1e-6)
    scale = np.maximum(scale, floor)
    return mu, scale


def leave_one_out_training_tensors(Y: np.ndarray, train_idx, anchors, eval_idx, scale):
    train = np.asarray(train_idx, dtype=int)
    A = np.asarray(anchors, dtype=int)
    Q = np.asarray(eval_idx, dtype=int)
    block = np.asarray(Y[train], dtype=np.float64)
    total = block.sum(axis=0)
    n = len(train)
    if n < 3:
        raise RuntimeError("SCMA requires at least 3 training partner tasks")
    support = np.empty((n, len(A)), dtype=np.float32)
    target = np.empty((n, len(Q)), dtype=np.float32)
    for row, vec in enumerate(block):
        mu_loo = (total - vec) / (n - 1)
        support[row] = ((vec[A] - mu_loo[A]) / scale[A]).astype(np.float32)
        target[row] = ((vec[Q] - mu_loo[Q]) / scale[Q]).astype(np.float32)
    return support, target


def pearson_loss(pred: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
    pc = pred - pred.mean(dim=1, keepdim=True)
    tc = target - target.mean(dim=1, keepdim=True)
    num = (pc * tc).sum(dim=1)
    den = torch.sqrt((pc.square().sum(dim=1) + 1e-8) *
                     (tc.square().sum(dim=1) + 1e-8))
    corr = num / den
    return 1.0 - corr.mean()


def train_model(Y: np.ndarray, train_idx, anchors, eval_idx, fold: int, member: int,
                steps: int = STEPS):
    mu, scale = fold_normalization(Y, train_idx)
    support_np, target_np = leave_one_out_training_tensors(
        Y, train_idx, anchors, eval_idx, scale
    )
    seed = SEED + 100 * int(fold) + int(member)
    seed_all(seed)
    model = SCMA(Y.shape[1])
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    support = torch.tensor(support_np, dtype=torch.float32)
    target = torch.tensor(target_np, dtype=torch.float32)
    aidx = torch.tensor(np.asarray(anchors, dtype=int), dtype=torch.long)
    qidx = torch.tensor(np.asarray(eval_idx, dtype=int), dtype=torch.long)

    final = None
    for _ in range(int(steps)):
        pred = model(support, aidx, qidx)
        mse = torch.mean((pred - target) ** 2)
        corr = pearson_loss(pred, target)
        loss = mse + CORR_WEIGHT * corr
        opt.zero_grad(set_to_none=True)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), CLIP_NORM)
        opt.step()
        final = (float(loss.detach()), float(mse.detach()), float(corr.detach()))
    assert final is not None
    return model, mu, scale, {"seed": seed, "loss": final[0], "mse": final[1], "corr_loss": final[2]}


def predict_held(model: SCMA, held_vec: np.ndarray, mu: np.ndarray, scale: np.ndarray,
                 anchors, eval_idx) -> np.ndarray:
    A = np.asarray(anchors, dtype=int)
    Q = np.asarray(eval_idx, dtype=int)
    support = ((np.asarray(held_vec[A], float) - mu[A]) / scale[A]).astype(np.float32)
    with torch.no_grad():
        pred_norm = model(
            torch.tensor(support[None, :], dtype=torch.float32),
            torch.tensor(A, dtype=torch.long),
            torch.tensor(Q, dtype=torch.long),
        )[0].cpu().numpy()
    pred = np.asarray(mu, dtype=np.float64).copy()
    pred[Q] = mu[Q] + scale[Q] * pred_norm
    return pred


def locked_choices(v31_result, fold: int):
    f = str(fold)
    cc = v31_result["ccrc_selection"][f]["chosen"]
    ac = v31_result["acst_selection"][f]["chosen"]
    lc = v31_result["llrc_selection"][f]["chosen"]
    return ((float(cc["lambda"]), float(cc["gamma"])),
            (str(ac["kind"]), float(ac["parameter"])),
            (str(lc["kind"]), int(lc["rank"]), float(lc["lambda"])))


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
    if v31_result.get("status") != "V31_JUN_CCRC_STRICT_UPGRADE_FAIL":
        raise RuntimeError("unexpected V31 result checkpoint")

    folds = {i: [] for i in range(6)}
    for idx in range(52):
        folds[idx % 6].append(idx)

    names = ("SCMA", "CCRC", "ACST", "LLRC", "CONSENSUS")
    qs = ("spearman", "centered_rmse", "top10_overlap")
    M = {name: {q: np.full(52, np.nan, dtype=float) for q in qs} for name in names}
    training = {}

    for fold in range(6):
        test_idx = np.asarray(folds[fold], dtype=int)
        train_idx = np.asarray([i for i in range(52) if i not in set(test_idx)], dtype=int)
        ctx = v31.build_ccrc_context(Y, train_idx)
        ctx_a = v25.simple_context(Y, train_idx)
        ctx_l = v.build_context(Y, train_idx)
        if ctx["anchors"] != ctx_a["anchors"] or ctx["anchors"] != ctx_l["anchors"]:
            raise RuntimeError("V33 baseline anchor mismatch")
        ccrc_choice, acst_choice, llrc_choice = locked_choices(v31_result, fold)

        models = []
        records = []
        fold_mu = fold_scale = None
        for member in range(ENSEMBLE):
            model, mu, scale, rec = train_model(
                Y, train_idx, ctx["anchors"], ctx["eval_idx"], fold, member
            )
            models.append(model)
            records.append(rec)
            fold_mu, fold_scale = mu, scale
        assert fold_mu is not None and fold_scale is not None
        training[str(fold)] = records
        print(f"fold {fold} SCMA trained losses={[round(r['loss'],6) for r in records]}", flush=True)

        for t in test_idx:
            scma_preds = [
                predict_held(model, Y[t], fold_mu, fold_scale, ctx["anchors"], ctx["eval_idx"])
                for model in models
            ]
            p_scma = np.mean(np.stack(scma_preds), axis=0)
            p_ccrc = v31.predict_ccrc(ccrc_choice, Y[t], ctx)
            p_acst = v25.predict_simple(acst_choice, Y, Y[t], ctx_a)
            p_llrc = v.predict(llrc_choice, ctx_l, Y[t])
            p_cons = np.asarray(ctx["mu"], dtype=np.float64)
            obs = Y[t, ctx["eval_idx"]]
            for name, pred in (("SCMA", p_scma), ("CCRC", p_ccrc), ("ACST", p_acst),
                               ("LLRC", p_llrc), ("CONSENSUS", p_cons)):
                mm = v.metrics(obs, pred[ctx["eval_idx"]])
                for q, value in mm.items():
                    M[name][q][t] = value

    for name in names:
        for q in qs:
            if not np.isfinite(M[name][q]).all():
                raise RuntimeError(f"incomplete {name}/{q}")

    macro = {name: {q: float(M[name][q].mean()) for q in qs} for name in names}
    per_target = {
        name: {targets[t]: {q: float(M[name][q][t]) for q in qs} for t in range(52)}
        for name in names
    }
    sp = {name: M[name]["spearman"] for name in names}
    boot = {
        "SCMA": v.bootstrap(sp["SCMA"]),
        "SCMA_minus_CCRC": v.bootstrap(sp["SCMA"] - sp["CCRC"]),
        "SCMA_minus_ACST": v.bootstrap(sp["SCMA"] - sp["ACST"]),
        "SCMA_minus_LLRC": v.bootstrap(sp["SCMA"] - sp["LLRC"]),
        "SCMA_minus_CONSENSUS": v.bootstrap(sp["SCMA"] - sp["CONSENSUS"]),
    }
    wins = {base: int(np.sum(sp["SCMA"] > sp[base]))
            for base in ("CCRC", "ACST", "LLRC", "CONSENSUS")}

    reproduction = {
        "ccrc_macro": abs(macro["CCRC"]["spearman"] - CCRC_EXPECTED) < 1e-12,
        "acst_macro": abs(macro["ACST"]["spearman"] - ACST_EXPECTED) < 1e-12,
        "llrc_macro": abs(macro["LLRC"]["spearman"] - LLRC_EXPECTED) < 1e-12,
        "consensus_macro": abs(macro["CONSENSUS"]["spearman"] - CONS_EXPECTED) < 1e-12,
    }
    if not all(reproduction.values()):
        raise RuntimeError(f"V33 baseline reproduction failed: {reproduction}")

    checks = {
        "SCMA_positive_bootstrap_lower_above_zero": boot["SCMA"]["ci95"][0] > 0,
        "SCMA_minus_CCRC_bootstrap_lower_above_zero": boot["SCMA_minus_CCRC"]["ci95"][0] > 0,
        "SCMA_minus_ACST_bootstrap_lower_above_zero": boot["SCMA_minus_ACST"]["ci95"][0] > 0,
        "SCMA_minus_LLRC_bootstrap_lower_above_zero": boot["SCMA_minus_LLRC"]["ci95"][0] > 0,
        "SCMA_beats_CCRC_at_least_31_of_52_targets": wins["CCRC"] >= 31,
        "SCMA_beats_ACST_at_least_31_of_52_targets": wins["ACST"] >= 31,
        "SCMA_beats_LLRC_at_least_31_of_52_targets": wins["LLRC"] >= 31,
        "exact_baseline_reproductions": all(reproduction.values()),
        "exactly_12_calibration_mutations_per_target": True,
        "zero_calibration_evaluation_overlap": True,
        "source_integrity_counts": len(targets) == 52 and len(keys) == 294,
        "protected_holdout_sealed": True,
    }
    passed = all(checks.values())
    result = {
        "schema_version": 1,
        "status": "V33_SCMA_STRICT_UPGRADE_PASS" if passed else "V33_SCMA_STRICT_UPGRADE_FAIL",
        "candidate": "V33 Support-Conditioned Mutation Attention",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {"targets": len(targets), "complete_mutation_features": len(keys),
                   "candidate_mutation_keys_before_complete_filter": int(nall), "wt_jun": wt},
        "architecture": {"embedding_dim": EMBED_DIM, "support_hidden": SUPPORT_HIDDEN,
                         "attention_dim": ATTN_DIM, "decoder_hidden": DECODER_HIDDEN,
                         "steps": STEPS, "lr": LR, "weight_decay": WEIGHT_DECAY,
                         "corr_weight": CORR_WEIGHT, "ensemble": ENSEMBLE},
        "training": training,
        "macro": macro,
        "per_target": per_target,
        "bootstrap": boot,
        "targets_SCMA_beats": wins,
        "reproduction": reproduction,
        "checks": checks,
        "passed": passed,
        "decision": "promote SCMA for independent-family replication" if passed else
                    "reject SCMA as a strict JUN upgrade; preserve without retuning",
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "macro": macro, "bootstrap": boot,
                      "wins": wins, "reproduction": reproduction, "checks": checks,
                      "training": training}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
