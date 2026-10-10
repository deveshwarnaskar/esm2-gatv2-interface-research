#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
from pathlib import Path

import numpy as np
import torch
from torch import nn

SEED = 20261010
AA = "ACDEFGHIKLMNPQRSTVWY"
AAIDX = {a: i for i, a in enumerate(AA)}
TARGETS = ["Aim21", "Arc18", "Bbc1", "Bzz1", "Lsb3", "Osh2", "Pan1", "Srv2"]
FOLDS = {
    0: ["Aim21", "Lsb3"],
    1: ["Arc18", "Osh2"],
    2: ["Bbc1", "Pan1"],
    3: ["Bzz1", "Srv2"],
}
SOURCE_COMMIT = "f6fbf472f0a23708d8771f00e1d1e17a5247107a"
TARGET_TSV_SHA = "424a0d69d9cc11af20ab70bcdb7d7f5bef94a742fead18173eee58f43f980a30"
PDB_SHA = "719da9e85fa1c74fef99bfe80d8dd0d3b97feed19c06bea4cf7527835a301bd8"
PMPNN_NPZ_SHA = "692191c8a609895b625a3f20841ef0b766a2c2f3a44f64f509e5ce454eed7021"
PMPNN_COMMIT = "8907e6671bfbfc92303b5f79c4b5e6ce47cdef57"
EPOCHS = 20
BATCH = 32
LR = 1e-3
WD = 1e-4
BOOT = 20000


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def seed_all(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def finite(x) -> float | None:
    try:
        y = float(x)
    except (TypeError, ValueError):
        return None
    return y if math.isfinite(y) else None


def load_native_myo3_panels(dms_dir: str | Path):
    """Return exact 58x8x20 complete-site dF tensor with WT states left NaN."""
    root = Path(dms_dir)
    y = np.full((58, len(TARGETS), 20), np.nan, dtype=np.float32)
    wt_by_pos: dict[int, str] = {}
    row_counts = {}
    for ti, target in enumerate(TARGETS):
        path = root / f"{target}_MYO3_Myo3.dat"
        if not path.exists():
            raise RuntimeError(f"missing frozen source file: {path}")
        seen = set()
        with path.open(encoding="utf-8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            required = {"locus", "domain", "interaction", "position", "wt_aa", "mut_aa", "sequence_type", "dF"}
            if not required.issubset(reader.fieldnames or []):
                raise RuntimeError(f"missing columns in {path.name}: {sorted(required-set(reader.fieldnames or []))}")
            for row in reader:
                if row["locus"] != "MYO3" or row["domain"] != "Myo3" or row["interaction"] != target:
                    continue
                if row["sequence_type"] != "non-synonymous":
                    continue
                pos = int(row["position"])
                w = row["wt_aa"].strip().upper()
                m = row["mut_aa"].strip().upper()
                val = finite(row["dF"])
                if not (1 <= pos <= 59 and w in AAIDX and m in AAIDX and w != m and val is not None):
                    raise RuntimeError(f"invalid canonical row in {path.name}: {row}")
                old = wt_by_pos.get(pos)
                if old is None:
                    wt_by_pos[pos] = w
                elif old != w:
                    raise RuntimeError(f"inconsistent WT at position {pos}: {old}/{w}")
                if pos == 59:
                    continue
                key = (pos, m)
                if key in seen:
                    raise RuntimeError(f"duplicate mutation in {path.name}: {key}")
                seen.add(key)
                y[pos - 1, ti, AAIDX[m]] = val
        row_counts[target] = len(seen)
        if len(seen) != 58 * 19:
            raise RuntimeError(f"{target}: expected 1102 canonical non-WT rows, got {len(seen)}")
    if set(wt_by_pos) != set(range(1, 60)):
        raise RuntimeError("Myo3 WT positions are not exactly 1..59")
    wt = "".join(wt_by_pos[i] for i in range(1, 60))
    for pi, w in enumerate(wt[:58]):
        measured = np.isfinite(y[pi])
        if measured[:, AAIDX[w]].any():
            raise RuntimeError(f"WT candidate unexpectedly measured at site {pi+1}")
        if not np.all(measured.sum(axis=1) == 19):
            raise RuntimeError(f"incomplete 19-AA panel at site {pi+1}")
    if int(np.isfinite(y).sum()) != 58 * 8 * 19:
        raise RuntimeError("native Myo3 measurement count mismatch")
    return wt, y, row_counts


def load_targets(tsv: str | Path):
    if sha256(tsv) != TARGET_TSV_SHA:
        raise RuntimeError("pinned target TSV hash mismatch")
    out = {}
    with open(tsv, encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gene = row["gene"].strip().upper()
            seq = row["sequence"].strip().upper()
            if gene and seq:
                out[gene] = seq
    for t in TARGETS:
        seq = out.get(t.upper())
        if not seq or any(a not in AAIDX for a in seq):
            raise RuntimeError(f"missing/noncanonical pinned sequence for {t}")
    return {t: out[t.upper()] for t in TARGETS}


def load_p0(npz_path: str | Path, wt: str):
    if sha256(npz_path) != PMPNN_NPZ_SHA:
        raise RuntimeError("official ProteinMPNN output hash mismatch")
    z = np.load(npz_path)
    logp = np.asarray(z["log_p"], np.float32)
    native = np.asarray(z["S"], np.int64)
    if logp.shape != (1, 69, 21) or native.shape != (69,):
        raise RuntimeError(f"unexpected ProteinMPNN tensor shapes: {logp.shape}, {native.shape}")
    if np.any(native[2:61] != np.array([AAIDX[a] for a in wt], dtype=np.int64)):
        raise RuntimeError("ProteinMPNN/PDB mapped native sequence does not equal frozen DMS WT")
    p20 = logp[0, 2:60, :20]
    p20 = p20 - np.logaddexp.reduce(p20, axis=1, keepdims=True)
    if p20.shape != (58, 20) or not np.isfinite(p20).all():
        raise RuntimeError("bad ProteinMPNN canonical prior")
    return p20.astype(np.float32)


def embed_esm2(wt: str, targets: dict[str, str]):
    import esm

    torch.set_num_threads(4)
    model, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()
    converter = alphabet.get_batch_converter()

    def residue_repr(label: str, seq: str):
        _, _, toks = converter([(label, seq)])
        with torch.no_grad():
            rep = model(toks, repr_layers=[6], return_contacts=False)["representations"][6]
        return rep[0, 1:len(seq)+1].cpu().numpy().astype(np.float32)

    site_raw = residue_repr("Myo3", wt)
    if site_raw.shape != (59, 320):
        raise RuntimeError(f"bad Myo3 ESM shape {site_raw.shape}")

    target_raw = []
    for target in TARGETS:
        seq = targets[target]
        total = np.zeros(320, dtype=np.float64)
        n = 0
        for start in range(0, len(seq), 900):
            chunk = seq[start:start+900]
            r = residue_repr(f"{target}:{start}", chunk)
            total += r.astype(np.float64).sum(axis=0)
            n += len(chunk)
        if n != len(seq):
            raise RuntimeError(f"chunk accounting mismatch {target}")
        target_raw.append((total / n).astype(np.float32))
    return site_raw[:58], np.stack(target_raw)


def deterministic_pca(x: np.ndarray, q: int, seed: int):
    """Outcome-free deterministic PCA with fixed-sign components."""
    x = np.asarray(x, np.float64)
    z = x - x.mean(0, keepdims=True)
    rg = np.random.default_rng(seed)
    omega = rg.standard_normal((z.shape[1], min(q + 8, z.shape[1])))
    y = z @ omega
    for _ in range(20):
        y = z @ (z.T @ y)
        y, _ = np.linalg.qr(y)
    b = y.T @ z
    _, _, vt = np.linalg.svd(b, full_matrices=False)
    components = vt[:q].T
    for j in range(components.shape[1]):
        k = int(np.argmax(np.abs(components[:, j])))
        if components[k, j] < 0:
            components[:, j] *= -1
    scores = z @ components
    sd = scores.std(0)
    sd = np.where(sd < 1e-8, 1.0, sd)
    return (scores / sd).astype(np.float32)


def rankdata(x):
    x = np.asarray(x)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), float)
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and x[order[j]] == x[order[i]]:
            j += 1
        ranks[order[i:j]] = (i + j - 1) / 2 + 1
        i = j
    return ranks


def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    if ra.std() == 0 or rb.std() == 0:
        return 0.0
    return float(np.corrcoef(ra, rb)[0, 1])


class OrderedKernel(nn.Module):
    def __init__(self):
        super().__init__()
        self.ctx = nn.Linear(22, 64)
        self.aa = nn.Embedding(20, 16)
        self.hidden = nn.Linear(96, 32)
        self.out = nn.Linear(32, 1)

    def row_scores(self, x, w):
        z = torch.tanh(self.ctx(x))
        cand = self.aa.weight
        ref = self.aa(w)
        z = z[:, None, :].expand(-1, 20, -1)
        ref = ref[:, None, :].expand(-1, 20, -1)
        cand = cand[None, :, :].expand(len(x), -1, -1)
        q = self.out(torch.tanh(self.hidden(torch.cat([z, ref, cand], dim=-1)))).squeeze(-1)
        return q.scatter(1, w[:, None], 0.0)


def candidate_indices(w_idx: int):
    return [i for i in range(20) if i != w_idx]


def train_fold(sitefeat, targetfeat, logp0, wt, y, train_targets, fold):
    seed_all(SEED + fold)
    model = OrderedKernel()
    opt = torch.optim.Adam(model.parameters(), lr=LR, weight_decay=WD)
    mse = nn.MSELoss()
    panels = [(p, t) for p in range(58) for t in train_targets]
    for epoch in range(EPOCHS):
        rg = np.random.default_rng(SEED + fold * 100 + epoch)
        order = rg.permutation(len(panels))
        for start in range(0, len(order), BATCH):
            sel = [panels[i] for i in order[start:start+BATCH]]
            pos = np.array([p for p, _ in sel], dtype=np.int64)
            tar = np.array([t for _, t in sel], dtype=np.int64)
            ctx = torch.tensor(np.concatenate([sitefeat[pos], targetfeat[tar]], axis=1), dtype=torch.float32)
            w = torch.tensor([AAIDX[wt[p]] for p in pos], dtype=torch.long)
            q = model.row_scores(ctx, w)
            prior = torch.tensor(logp0[pos], dtype=torch.float32)
            logk = torch.log_softmax(prior + q, dim=1)
            pred_rows, obs_rows = [], []
            for j, p in enumerate(pos):
                inds = candidate_indices(AAIDX[wt[p]])
                pred_rows.append(logk[j, inds] - logk[j, AAIDX[wt[p]]])
                obs_rows.append(torch.tensor(y[p, tar[j], inds], dtype=torch.float32))
            pred = torch.stack(pred_rows)
            obs = torch.stack(obs_rows)
            pred = pred - pred.mean(1, keepdim=True)
            obs = obs - obs.mean(1, keepdim=True)
            loss = mse(pred, obs)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
    return model


@torch.no_grad()
def eval_panel(model, p, t, sitefeat, targetfeat, logp0, wt, y, mean_target):
    widx = AAIDX[wt[p]]
    inds = candidate_indices(widx)
    ctx = torch.tensor(np.concatenate([sitefeat[p], targetfeat[t]])[None], dtype=torch.float32)
    w = torch.tensor([widx], dtype=torch.long)
    q = model.row_scores(ctx, w)[0]
    prior = torch.tensor(logp0[p], dtype=torch.float32)
    logk = torch.log_softmax(prior + q, dim=0)
    logq = torch.log_softmax(q, dim=0)
    logp = torch.log_softmax(prior, dim=0)
    ctxm = torch.tensor(np.concatenate([sitefeat[p], mean_target])[None], dtype=torch.float32)
    qm = model.row_scores(ctxm, w)[0]
    logkm = torch.log_softmax(prior + qm, dim=0)
    obs = y[p, t, inds].astype(np.float64)
    arms = {
        "K": logk[inds].cpu().numpy().astype(np.float64),
        "Q": logq[inds].cpu().numpy().astype(np.float64),
        "P0": logp[inds].cpu().numpy().astype(np.float64),
        "K_meanT": logkm[inds].cpu().numpy().astype(np.float64),
    }
    return obs, arms, q, logk, prior


def panel_metrics(obs, pred):
    obs = np.asarray(obs, float)
    pred = np.asarray(pred, float)
    oc = obs - obs.mean()
    pc = pred - pred.mean()
    best = int(np.argmax(obs))
    top3 = np.argsort(pred)[-3:]
    return {
        "spearman": spearman(obs, pred),
        "centered_rmse": float(np.sqrt(np.mean((oc - pc) ** 2))),
        "top1": float(int(np.argmax(pred)) == best),
        "top3": float(best in set(map(int, top3))),
    }


def stratified_bootstrap(arr, repeats=BOOT, seed=SEED):
    """arr shape [8,58], equal target weights."""
    arr = np.asarray(arr, float)
    if arr.shape != (8, 58):
        raise ValueError(f"expected [8,58], got {arr.shape}")
    rg = np.random.default_rng(seed)
    vals = np.empty(repeats, dtype=np.float64)
    for i in range(repeats):
        total = 0.0
        for t in range(8):
            idx = rg.integers(0, 58, size=58)
            total += arr[t, idx].mean()
        vals[i] = total / 8
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return {"mean": float(arr.mean()), "ci95": [float(lo), float(hi)], "repeats": repeats, "seed": seed}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dms-dir", required=True)
    ap.add_argument("--target-tsv", required=True)
    ap.add_argument("--proteinmpnn-npz", required=True)
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    torch.set_num_threads(4)
    if sha256(args.pdb) != PDB_SHA:
        raise RuntimeError("frozen 1RUW PDB hash mismatch")

    wt, y, row_counts = load_native_myo3_panels(args.dms_dir)
    expected_wt = "PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt != expected_wt:
        raise RuntimeError(f"unexpected Myo3 WT: {wt}")

    targets = load_targets(args.target_tsv)
    logp0 = load_p0(args.proteinmpnn_npz, wt)
    print("input integrity PASS: 58 common-complete sites x 8 targets x 19 candidates", flush=True)

    site_raw, target_raw = embed_esm2(wt, targets)
    sitefeat = deterministic_pca(site_raw, 16, SEED + 1)
    targetfeat = deterministic_pca(target_raw, 6, SEED + 2)

    arm_names = ("K", "Q", "P0", "K_meanT")
    metrics = {a: {m: np.full((8, 58), np.nan, dtype=np.float64)
                   for m in ("spearman", "centered_rmse", "top1", "top3")}
               for a in arm_names}
    sanity_rows, sanity_diag, sanity_identity = [], [], []
    params = None

    for fold in range(4):
        test_names = FOLDS[fold]
        test_idx = np.array([TARGETS.index(t) for t in test_names], dtype=int)
        train_idx = np.array([i for i in range(8) if i not in set(test_idx)], dtype=int)
        mean_target = targetfeat[train_idx].mean(axis=0)
        print(f"fold {fold} test={test_names}", flush=True)
        model = train_fold(sitefeat, targetfeat, logp0, wt, y, train_idx, fold)
        if params is None:
            params = sum(p.numel() for p in model.parameters())
        model.eval()
        for t in test_idx:
            for p in range(58):
                obs, arms, q, logk, prior = eval_panel(
                    model, p, t, sitefeat, targetfeat, logp0, wt, y, mean_target
                )
                for arm, pred in arms.items():
                    pm = panel_metrics(obs, pred)
                    for name, val in pm.items():
                        metrics[arm][name][t, p] = val
                widx = AAIDX[wt[p]]
                row_sum = float(torch.softmax(prior + q, 0).sum().sub(1).abs())
                diag = float(q[widx].abs())
                inds = candidate_indices(widx)
                m = inds[(p + t) % len(inds)]
                identity = float(abs(
                    (logk[m] - logk[widx]).item()
                    - ((prior[m] - prior[widx]).item() + q[m].item())
                ))
                sanity_rows.append(row_sum)
                sanity_diag.append(diag)
                sanity_identity.append(identity)
        del model

    for arm in arm_names:
        for name in metrics[arm]:
            if not np.isfinite(metrics[arm][name]).all():
                raise RuntimeError(f"incomplete OOF metric {arm}/{name}")

    macro = {}
    per_target = {}
    for arm in arm_names:
        macro[arm] = {m: float(metrics[arm][m].mean()) for m in metrics[arm]}
        per_target[arm] = {
            TARGETS[t]: {m: float(metrics[arm][m][t].mean()) for m in metrics[arm]}
            for t in range(8)
        }

    sp = {a: metrics[a]["spearman"] for a in arm_names}
    boot_k = stratified_bootstrap(sp["K"])
    boot_k_p0 = stratified_bootstrap(sp["K"] - sp["P0"])
    boot_k_q = stratified_bootstrap(sp["K"] - sp["Q"])
    boot_k_mean = stratified_bootstrap(sp["K"] - sp["K_meanT"])
    wins = sum(per_target["K"][t]["spearman"] > per_target["P0"][t]["spearman"] for t in TARGETS)
    sanity = {
        "max_row_sum_error": float(max(sanity_rows)),
        "max_diagonal_abs": float(max(sanity_diag)),
        "max_logodds_identity_error": float(max(sanity_identity)),
    }
    checks = {
        "K_positive_bootstrap": macro["K"]["spearman"] > 0 and boot_k["ci95"][0] > 0,
        "K_minus_P0_bootstrap_lower_above_zero": boot_k_p0["ci95"][0] > 0,
        "K_minus_K_meanT_bootstrap_lower_above_zero": boot_k_mean["ci95"][0] > 0,
        "K_within_0p01_of_Q_or_exceeds": macro["K"]["spearman"] >= macro["Q"]["spearman"] - 0.01,
        "K_beats_P0_at_least_5_of_8_targets": wins >= 5,
        "kernel_sanity": sanity["max_row_sum_error"] <= 1e-6
            and sanity["max_diagonal_abs"] == 0.0
            and sanity["max_logodds_identity_error"] <= 1e-6,
    }
    passed = all(checks.values())

    esm_ck = Path.home() / ".cache/torch/hub/checkpoints/esm2_t6_8M_UR50D.pt"
    out = {
        "schema_version": 1,
        "status": "V19_REFERENCE_KERNEL_SH3_MYO3_CONFIRMATION_PASS" if passed
                  else "V19_REFERENCE_KERNEL_SH3_MYO3_CONFIRMATION_FAIL",
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {
            "study": "Dibyachintan et al. Nature Communications 2025",
            "source_commit": SOURCE_COMMIT,
            "native_background": "MYO3/Myo3",
            "dms_dir": str(args.dms_dir),
            "target_tsv_sha256": sha256(args.target_tsv),
            "pdb_1ruw_sha256": sha256(args.pdb),
            "proteinmpnn_output_sha256": sha256(args.proteinmpnn_npz),
            "proteinmpnn_commit": PMPNN_COMMIT,
            "esm2_checkpoint_sha256": sha256(esm_ck) if esm_ck.exists() else None,
        },
        "cohort": {
            "sites": 58,
            "targets": TARGETS,
            "nonwt_candidates_per_panel": 19,
            "panels": 58 * 8,
            "measurements": int(np.isfinite(y).sum()),
            "row_counts": row_counts,
            "wt_sequence": wt,
        },
        "config": {
            "seed": SEED,
            "epochs": EPOCHS,
            "batch_panels": BATCH,
            "lr": LR,
            "weight_decay": WD,
            "folds": FOLDS,
            "site_pca": 16,
            "target_pca": 6,
            "target_chunk_residues": 900,
            "loss": "within-panel centered MSE on 19 K mutation log-odds",
            "arms": "same q weights: K, Q, P0, K_meanT",
            "trainable_parameters": params,
        },
        "macro": macro,
        "per_target": per_target,
        "bootstrap": {
            "K": boot_k,
            "K_minus_P0": boot_k_p0,
            "K_minus_Q": boot_k_q,
            "K_minus_K_meanT": boot_k_mean,
        },
        "targets_K_beats_P0": int(wins),
        "sanity": sanity,
        "checks": checks,
        "passed": passed,
        "decision": (
            "reference-conditioned kernel survives independent SH3 full-candidate weight-tied confirmation; "
            "proceed to exact-mechanism audit/integration without claiming worldwide novelty"
            if passed else
            "exact reference-conditioned kernel fails preregistered SH3 confirmation; preserve result and stop this candidate"
        ),
    }
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": out["status"],
        "macro": macro,
        "bootstrap": out["bootstrap"],
        "targets_K_beats_P0": wins,
        "sanity": sanity,
        "checks": checks,
    }, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
