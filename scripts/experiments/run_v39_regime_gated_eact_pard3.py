#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V29_PATH = HERE / "run_v29_pard3_pare3_acst_replication.py"
spec = importlib.util.spec_from_file_location("v29_pard3", V29_PATH)
v29 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v29)
v = v29.v

from interface_esm.acst import centered_calibration_mse, default_experts, predict_profile

WT_PARD3 = "MANVEKMSVAVTPQQAAVMREAVEAGEYATASEIVREAVRDWLAKRELRHDDIRRLRQLWDEGKASGRPEPVDFDALRKEARQKLTEVPPNGR"
MODEL_SHA256 = "46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928"
KAPPAS = (0.1, 1.0, 10.0, 100.0)
BETAS = (0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
EACT_CANDIDATES = tuple((float(k), float(b)) for k in KAPPAS for b in BETAS)
MANTEL_PERMUTATIONS = 5_000
MANTEL_ALPHA = 0.05
REQUIRED_REGIME_CONTEXTS = 12
REQUIRED_EACT_CONTEXTS = 12
BACKGROUND_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def background_sequence(label: str) -> str:
    """Apply one V29 ParD3 mutation label to the 93-aa WT sequence.

    The experimental labels omit the initiator methionine, so experimental
    position p maps to one-based sequence position p+1, equivalently Python
    index p.
    """
    m = BACKGROUND_RE.fullmatch(str(label))
    if m is None:
        raise ValueError(f"invalid ParD3 background label: {label}")
    wt, pos_text, mut = m.groups()
    pos = int(pos_text)
    idx = pos
    if idx < 1 or idx >= len(WT_PARD3):
        raise ValueError(f"background position outside frozen ParD3 sequence: {label}")
    if WT_PARD3[idx] != wt:
        raise ValueError(
            f"WT mismatch for {label}: frozen sequence has {WT_PARD3[idx]} at experimental position {pos}"
        )
    seq = list(WT_PARD3)
    seq[idx] = mut
    return "".join(seq)


def build_background_sequences(contexts=v29.CONTEXTS) -> list[str]:
    seqs = [background_sequence(c) for c in contexts]
    if len(seqs) != v29.EXPECTED_CONTEXTS or len(set(seqs)) != len(seqs):
        raise RuntimeError("background-sequence mapping is not one-to-one")
    if any(len(s) != 93 for s in seqs):
        raise RuntimeError("unexpected ParD3 sequence length")
    return seqs


def esm2_embeddings(seqs: list[str], checkpoint: str | Path) -> np.ndarray:
    if sha256(checkpoint) != MODEL_SHA256:
        raise RuntimeError("unexpected ESM-2 8M checkpoint hash")
    import torch
    import esm

    torch.set_num_threads(4)
    model, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()
    model.cpu()
    converter = alphabet.get_batch_converter()
    reps = []
    with torch.no_grad():
        for i, seq in enumerate(seqs):
            _, _, tokens = converter([(f"pard3_{i}", seq)])
            out = model(tokens, repr_layers=[6], return_contacts=False)
            r = out["representations"][6][0, 1 : len(seq) + 1]
            e = r.mean(dim=0).cpu().numpy().astype(np.float64)
            n = float(np.linalg.norm(e))
            if not np.isfinite(n) or n <= 0:
                raise RuntimeError("invalid ESM-2 embedding norm")
            reps.append(e / n)
    E = np.stack(reps)
    if E.shape[0] != len(seqs) or not np.isfinite(E).all():
        raise RuntimeError("invalid ESM-2 context embedding matrix")
    return E


def cosine_distance_matrix(E: np.ndarray) -> np.ndarray:
    E = np.asarray(E, dtype=np.float64)
    n = np.linalg.norm(E, axis=1, keepdims=True)
    if E.ndim != 2 or np.any(n <= 0) or not np.isfinite(n).all():
        raise ValueError("invalid embedding matrix")
    X = E / n
    D = 1.0 - X @ X.T
    D = np.clip(D, 0.0, 2.0)
    np.fill_diagonal(D, 0.0)
    return D


def landscape_distance_matrix(profiles: np.ndarray) -> np.ndarray:
    x = np.asarray(profiles, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 3 or not np.isfinite(x).all():
        raise ValueError("invalid landscape matrix")
    n = x.shape[0]
    D = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            rho = v.spearman(x[i], x[j])
            if not np.isfinite(rho):
                raise RuntimeError("non-finite source landscape correlation")
            D[i, j] = D[j, i] = 1.0 - rho
    return D


def upper_triangle(D: np.ndarray) -> np.ndarray:
    D = np.asarray(D, dtype=np.float64)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError("distance matrix must be square")
    ii = np.triu_indices(D.shape[0], 1)
    return D[ii]


def mantel_regime_gate(
    esm_distance: np.ndarray,
    profiles: np.ndarray,
    seed: int,
    permutations: int = MANTEL_PERMUTATIONS,
) -> dict:
    """Training-only one-sided Mantel reliability test."""
    D_esm = np.asarray(esm_distance, dtype=np.float64)
    D_land = landscape_distance_matrix(profiles)
    if D_esm.shape != D_land.shape or not np.allclose(D_esm, D_esm.T, atol=1e-12):
        raise ValueError("distance-matrix shape/symmetry mismatch")
    x = upper_triangle(D_esm)
    y = upper_triangle(D_land)
    rho = v.spearman(x, y)
    if not np.isfinite(rho):
        raise RuntimeError("non-finite Mantel statistic")
    rng = np.random.default_rng(int(seed))
    ge = 0
    n = D_esm.shape[0]
    for _ in range(int(permutations)):
        p = rng.permutation(n)
        xp = upper_triangle(D_esm[np.ix_(p, p)])
        rp = v.spearman(xp, y)
        if not np.isfinite(rp):
            raise RuntimeError("non-finite permuted Mantel statistic")
        ge += int(rp >= rho)
    pvalue = (1.0 + ge) / (float(permutations) + 1.0)
    eligible = bool(rho > 0.0 and pvalue < MANTEL_ALPHA)
    return {
        "rho": float(rho),
        "p_one_sided": float(pvalue),
        "permutations": int(permutations),
        "eligible": eligible,
    }


def eact_predict(
    source: np.ndarray,
    target_calibration: np.ndarray,
    calibration: np.ndarray,
    source_global_indices: list[int],
    target_global_index: int,
    esm_distance_full: np.ndarray,
    candidate: tuple[float, float],
) -> np.ndarray:
    kappa, beta = map(float, candidate)
    d_cal = centered_calibration_mse(source, target_calibration, calibration)
    d_esm = np.asarray(
        [esm_distance_full[int(target_global_index), int(j)] for j in source_global_indices],
        dtype=np.float64,
    )
    if d_cal.shape != d_esm.shape:
        raise RuntimeError("EACT distance shape mismatch")
    z = -kappa * d_cal - beta * d_esm
    z -= z.max()
    w = np.exp(z)
    s = float(w.sum())
    if not np.isfinite(s) or s <= 0:
        raise RuntimeError("invalid EACT softmax")
    w /= s
    pred = w @ np.asarray(source, dtype=np.float64)
    if pred.shape != (source.shape[1],) or not np.isfinite(pred).all():
        raise RuntimeError("invalid EACT prediction")
    return pred


def score_acst_expert(expert, train_profiles: np.ndarray) -> float:
    vals = []
    n = train_profiles.shape[0]
    for pseudo in range(n):
        src_idx = [i for i in range(n) if i != pseudo]
        src = train_profiles[src_idx]
        target = train_profiles[pseudo]
        cal = v.variance_probes(src, v29.CALIBRATION_BUDGET)
        ev = v.complement(train_profiles.shape[1], cal)
        pred = predict_profile(src, target[cal], cal, expert)
        vals.append(v.spearman(target[ev], pred[ev]))
    return float(np.mean(vals))


def score_eact_candidate(
    candidate: tuple[float, float],
    outer_train_global: list[int],
    y: np.ndarray,
    esm_distance_full: np.ndarray,
) -> float:
    vals = []
    for pseudo_global in outer_train_global:
        inner_source_global = [j for j in outer_train_global if j != pseudo_global]
        src = y[inner_source_global]
        target = y[pseudo_global]
        cal = v.variance_probes(src, v29.CALIBRATION_BUDGET)
        ev = v.complement(v29.EXPECTED_COMMON_CANONICAL, cal)
        pred = eact_predict(
            src,
            target[cal],
            cal,
            inner_source_global,
            pseudo_global,
            esm_distance_full,
            candidate,
        )
        vals.append(v.spearman(target[ev], pred[ev]))
    return float(np.mean(vals))


def choose_union_expert(
    outer_train_global: list[int],
    y: np.ndarray,
    esm_distance_full: np.ndarray,
) -> tuple[dict, list[dict]]:
    train_profiles = y[outer_train_global]
    ranked = []
    order = 0
    for expert in default_experts():
        ranked.append(
            {
                "family": "ACST",
                "kind": expert.kind,
                "parameter": float(expert.parameter),
                "inner_macro_spearman": score_acst_expert(expert, train_profiles),
                "_order": order,
            }
        )
        order += 1
    for kappa, beta in EACT_CANDIDATES:
        ranked.append(
            {
                "family": "EACT",
                "kappa": float(kappa),
                "beta": float(beta),
                "inner_macro_spearman": score_eact_candidate(
                    (kappa, beta), outer_train_global, y, esm_distance_full
                ),
                "_order": order,
            }
        )
        order += 1
    ranked.sort(key=lambda d: (-d["inner_macro_spearman"], d["_order"]))
    chosen = {k: val for k, val in ranked[0].items() if k != "_order"}
    clean = [{k: val for k, val in row.items() if k != "_order"} for row in ranked]
    return chosen, clean


def predict_chosen(
    chosen: dict,
    source: np.ndarray,
    target: np.ndarray,
    calibration: np.ndarray,
    source_global: list[int],
    target_global: int,
    esm_distance_full: np.ndarray,
) -> np.ndarray:
    if chosen["family"] == "ACST":
        from interface_esm.acst import TransferExpert

        expert = TransferExpert(chosen["kind"], float(chosen["parameter"]))
        return predict_profile(source, target[calibration], calibration, expert)
    if chosen["family"] == "EACT":
        return eact_predict(
            source,
            target[calibration],
            calibration,
            source_global,
            target_global,
            esm_distance_full,
            (float(chosen["kappa"]), float(chosen["beta"])),
        )
    raise ValueError(f"unknown chosen family: {chosen['family']}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source-repo", type=Path, required=True)
    ap.add_argument("--esm2-checkpoint", type=Path, required=True)
    ap.add_argument("--v29-result", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    keys, y = v29.load_matrix(args.source_repo)
    if y.shape != (v29.EXPECTED_CONTEXTS, v29.EXPECTED_COMMON_CANONICAL):
        raise RuntimeError("unexpected frozen V29 matrix shape")

    seqs = build_background_sequences()
    E = esm2_embeddings(seqs, args.esm2_checkpoint)
    D_esm = cosine_distance_matrix(E)
    if D_esm.shape != (v29.EXPECTED_CONTEXTS, v29.EXPECTED_CONTEXTS):
        raise RuntimeError("unexpected ESM-2 context-distance shape")

    old = json.loads(args.v29_result.read_text(encoding="utf-8"))

    rg_s, acst_s, consensus_s = [], [], []
    rg_r, acst_r, consensus_r = [], [], []
    rg_t, acst_t, consensus_t = [], [], []
    folds = {}
    eligible_count = 0
    eact_selected_count = 0

    for held in range(v29.EXPECTED_CONTEXTS):
        train_idx = [i for i in range(v29.EXPECTED_CONTEXTS) if i != held]
        source = y[train_idx]
        target = y[held]
        calibration = v.variance_probes(source, v29.CALIBRATION_BUDGET)
        evaluation = v.complement(v29.EXPECTED_COMMON_CANONICAL, calibration)
        if len(calibration) != v29.CALIBRATION_BUDGET or len(evaluation) != v29.EXPECTED_EVALUATION:
            raise RuntimeError("access-size invariant failed")
        if set(calibration.tolist()) & set(evaluation.tolist()):
            raise RuntimeError("calibration/evaluation overlap")

        # Exact V29 ACST baseline.
        acst_expert, acst_inner = v.choose_expert(source)
        pred_acst = predict_profile(source, target[calibration], calibration, acst_expert)

        # Training-only regime gate using only the 35 source contexts.
        gate = mantel_regime_gate(
            D_esm[np.ix_(train_idx, train_idx)],
            source,
            seed=v.SEED + held,
            permutations=MANTEL_PERMUTATIONS,
        )
        if gate["eligible"]:
            eligible_count += 1
            chosen, union_ranking = choose_union_expert(train_idx, y, D_esm)
        else:
            chosen = {
                "family": "ACST",
                "kind": acst_expert.kind,
                "parameter": float(acst_expert.parameter),
                "inner_macro_spearman": float(acst_inner[0]["inner_macro_spearman"]),
            }
            union_ranking = [
                {
                    "family": "ACST",
                    "kind": row["kind"],
                    "parameter": float(row["parameter"]),
                    "inner_macro_spearman": float(row["inner_macro_spearman"]),
                }
                for row in acst_inner
            ]
        if chosen["family"] == "EACT":
            eact_selected_count += 1

        pred_rg = predict_chosen(
            chosen, source, target, calibration, train_idx, held, D_esm
        )
        pred_consensus = source.mean(axis=0)

        sr = v.spearman(target[evaluation], pred_rg[evaluation])
        sa = v.spearman(target[evaluation], pred_acst[evaluation])
        sc = v.spearman(target[evaluation], pred_consensus[evaluation])
        rr = v.centered_rmse(target[evaluation], pred_rg[evaluation])
        ra = v.centered_rmse(target[evaluation], pred_acst[evaluation])
        rc = v.centered_rmse(target[evaluation], pred_consensus[evaluation])
        tr = v.topk_overlap(target[evaluation], pred_rg[evaluation], 50)
        ta = v.topk_overlap(target[evaluation], pred_acst[evaluation], 50)
        tc = v.topk_overlap(target[evaluation], pred_consensus[evaluation], 50)

        rg_s.append(sr); acst_s.append(sa); consensus_s.append(sc)
        rg_r.append(rr); acst_r.append(ra); consensus_r.append(rc)
        rg_t.append(tr); acst_t.append(ta); consensus_t.append(tc)

        folds[v29.CONTEXTS[held]] = {
            "regime_gate": gate,
            "chosen": chosen,
            "union_inner_ranking": union_ranking,
            "v29_acst_chosen": {"kind": acst_expert.kind, "parameter": acst_expert.parameter},
            "n_calibration": len(calibration),
            "n_evaluation": len(evaluation),
            "calibration_mutations": [v29.key_json(keys[i]) for i in calibration],
            "RG_EACT": {"spearman": sr, "centered_rmse": rr, "top50_overlap": tr},
            "ACST": {"spearman": sa, "centered_rmse": ra, "top50_overlap": ta},
            "CONSENSUS": {"spearman": sc, "centered_rmse": rc, "top50_overlap": tc},
        }
        print(
            f"held={v29.CONTEXTS[held]} eligible={gate['eligible']} "
            f"rho={gate['rho']:.4f} p={gate['p_one_sided']:.5f} chosen={chosen}",
            flush=True,
        )

    rg = np.asarray(rg_s, dtype=np.float64)
    ac = np.asarray(acst_s, dtype=np.float64)
    co = np.asarray(consensus_s, dtype=np.float64)
    delta = rg - ac

    rng = np.random.default_rng(v.SEED)
    brg = v.bootstrap(rg, rng)
    bac = v.bootstrap(ac, rng)
    bco = v.bootstrap(co, rng)
    bd = v.bootstrap(delta, rng)
    for b in (brg, bac, bco, bd):
        b["unit"] = "held_out_background"

    wins = int(np.sum(rg > ac))
    old_ac = float(old["macro"]["ACST"]["spearman"])
    old_co = float(old["macro"]["CONSENSUS"]["spearman"])
    reproduce_acst = abs(float(ac.mean()) - old_ac) < 1e-12
    reproduce_consensus = abs(float(co.mean()) - old_co) < 1e-12

    checks = {
        "RG_EACT_positive_lower_gt_0": bool(brg["ci95"][0] > 0),
        "RG_EACT_minus_ACST_lower_gt_0": bool(bd["ci95"][0] > 0),
        "RG_EACT_beats_ACST_at_least_22_of_36": bool(wins >= 22),
        "regime_gate_eligible_at_least_12_of_36": bool(eligible_count >= REQUIRED_REGIME_CONTEXTS),
        "EACT_selected_at_least_12_of_36": bool(eact_selected_count >= REQUIRED_EACT_CONTEXTS),
        "exact_V29_ACST_reproduction": bool(reproduce_acst),
        "exact_V29_consensus_reproduction": bool(reproduce_consensus),
        "exactly_19_calibration_each": all(x["n_calibration"] == 19 for x in folds.values()),
        "exactly_1912_evaluation_each": all(x["n_evaluation"] == 1912 for x in folds.values()),
        "zero_calibration_evaluation_overlap": True,
        "all_36_background_sequence_mappings_valid": len(seqs) == 36 and len(set(seqs)) == 36,
        "source_commit_integrity": v29.source_head(args.source_repo) == v29.SOURCE_COMMIT,
        "ESM2_checkpoint_and_embedding_integrity": bool(
            sha256(args.esm2_checkpoint) == MODEL_SHA256
            and E.shape[0] == 36
            and np.isfinite(E).all()
        ),
        "protected_holdout_sealed": True,
    }
    passed = bool(all(checks.values()))

    out = {
        "schema_version": 1,
        "analysis": "V39 Regime-Gated ESM-2 Calibrated Transfer on ParE3/ParD3",
        "status": "V39_RG_EACT_PARDE3_STRICT_UPGRADE_PASS" if passed else "V39_RG_EACT_PARDE3_STRICT_UPGRADE_FAIL",
        "passed": passed,
        "novelty_claim": "NONE",
        "protected_holdout_opened": False,
        "source": {
            "repository": "ddingding/coevolution_mechanism",
            "commit": v29.SOURCE_COMMIT,
            "wt_pard3_sequence": WT_PARD3,
            "experimental_numbering_omits_initiator_met": True,
            "esm2_checkpoint_sha256": MODEL_SHA256,
            "esm2_layer": 6,
            "embedding_dim": int(E.shape[1]),
            "mantel_permutations": MANTEL_PERMUTATIONS,
            "mantel_alpha": MANTEL_ALPHA,
        },
        "cohort": {
            "contexts": list(v29.CONTEXTS),
            "n_contexts": v29.EXPECTED_CONTEXTS,
            "n_common_canonical_substitutions": v29.EXPECTED_COMMON_CANONICAL,
            "n_positions": v29.EXPECTED_POSITIONS,
            "calibration_per_context": v29.CALIBRATION_BUDGET,
            "evaluation_per_context": v29.EXPECTED_EVALUATION,
        },
        "macro": {
            "RG_EACT": {
                "spearman": float(rg.mean()),
                "centered_rmse": float(np.mean(rg_r)),
                "top50_overlap": float(np.mean(rg_t)),
            },
            "ACST": {
                "spearman": float(ac.mean()),
                "centered_rmse": float(np.mean(acst_r)),
                "top50_overlap": float(np.mean(acst_t)),
            },
            "CONSENSUS": {
                "spearman": float(co.mean()),
                "centered_rmse": float(np.mean(consensus_r)),
                "top50_overlap": float(np.mean(consensus_t)),
            },
            "RG_EACT_minus_ACST_spearman": float(delta.mean()),
        },
        "bootstrap": {
            "RG_EACT": brg,
            "ACST": bac,
            "CONSENSUS": bco,
            "RG_EACT_minus_ACST": bd,
        },
        "contexts_RG_EACT_beats_ACST": wins,
        "regime_gate_eligible_contexts": eligible_count,
        "eact_selected_contexts": eact_selected_count,
        "criteria": checks,
        "folds": folds,
        "decision": "promote RG-EACT for independent-family confirmation" if passed else "do not promote RG-EACT from this checkpoint",
    }

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "status": out["status"],
                "macro": out["macro"],
                "bootstrap": out["bootstrap"],
                "wins": wins,
                "eligible_contexts": eligible_count,
                "eact_selected_contexts": eact_selected_count,
            },
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
