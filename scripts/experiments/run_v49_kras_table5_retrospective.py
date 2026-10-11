#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import types
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


# Load only the frozen statistical ACST component. The package __init__ imports
# legacy graph/torch code which is irrelevant to this non-parametric scorer.
_interface_pkg = types.ModuleType("interface_esm")
_interface_pkg.__path__ = [str(ROOT / "src" / "interface_esm")]
sys.modules["interface_esm"] = _interface_pkg
_acst = _load("interface_esm.acst", ROOT / "src" / "interface_esm" / "acst.py")
setattr(_interface_pkg, "acst", _acst)

v28t5 = _load("v28t5", HERE / "run_v28_kras_table5_confident_acst.py")
v28 = v28t5.v

ASSAYS = tuple(v28t5.ASSAYS)
BUDGET = int(v28t5.BUDGET)
EXPECTED = int(v28t5.EXPECTED)
EVAL = int(v28t5.EVAL)
SEED = 20261010
MANTEL_PERMUTATIONS = 5_000
MANTEL_ALPHA = 0.05
TAUS = (0.1, 1.0, 10.0, 100.0)
BETAS = (0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
SACT_CANDIDATES = tuple((tau, beta) for tau in TAUS for beta in BETAS)

# Frozen before this score run in docs/V49_KRAS_RETROSPECTIVE_CONFIRMATION_FREEZE_20261011.md
RCSB_ENTITIES = {
    "RAF1": ("6VJJ", "2"),
    "PIK3CG": ("1HE8", "1"),
    "RALGDS": ("1LFD", "1"),
    "SOS1": ("1NVW", "2"),
    "DARPin K27": ("5O2S", "2"),
    "DARPin K55": ("5MLA", "2"),
}


def levenshtein(a: str, b: str) -> int:
    a = str(a).upper(); b = str(b).upper()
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
    return 0.0 if den == 0 else float(levenshtein(a, b) / den)


def sequence_distance_matrix(names, seqs) -> np.ndarray:
    n = len(names)
    out = np.zeros((n, n), dtype=np.float64)
    for i, ni in enumerate(names):
        for j in range(i + 1, n):
            d = normalized_sequence_distance(seqs[ni], seqs[names[j]])
            out[i, j] = out[j, i] = d
    return out


def upper_triangle(D: np.ndarray) -> np.ndarray:
    D = np.asarray(D, dtype=np.float64)
    if D.ndim != 2 or D.shape[0] != D.shape[1]:
        raise ValueError("distance matrix must be square")
    return D[np.triu_indices(D.shape[0], 1)]


def landscape_distance_matrix(profiles: np.ndarray) -> np.ndarray:
    x = np.asarray(profiles, dtype=np.float64)
    if x.ndim != 2 or x.shape[0] < 3 or not np.isfinite(x).all():
        raise ValueError("invalid source landscape matrix")
    out = np.zeros((x.shape[0], x.shape[0]), dtype=np.float64)
    for i in range(x.shape[0]):
        for j in range(i + 1, x.shape[0]):
            rho = v28.spearman(x[i], x[j])
            if not np.isfinite(rho):
                raise RuntimeError("non-finite source landscape correlation")
            out[i, j] = out[j, i] = 1.0 - rho
    return out


def mantel_regime_gate(sequence_distance: np.ndarray, source_profiles: np.ndarray, seed: int) -> dict:
    D_seq = np.asarray(sequence_distance, dtype=np.float64)
    D_land = landscape_distance_matrix(source_profiles)
    if D_seq.shape != D_land.shape:
        raise ValueError("distance-matrix shape mismatch")
    if not np.allclose(D_seq, D_seq.T, atol=1e-12, rtol=0):
        raise ValueError("sequence-distance matrix is not symmetric")
    x = upper_triangle(D_seq); y = upper_triangle(D_land)
    rho = v28.spearman(x, y)
    if not np.isfinite(rho):
        raise RuntimeError("non-finite Mantel statistic")
    rng = np.random.default_rng(int(seed))
    ge = 0; n = D_seq.shape[0]
    for _ in range(MANTEL_PERMUTATIONS):
        p = rng.permutation(n)
        rp = v28.spearman(upper_triangle(D_seq[np.ix_(p, p)]), y)
        if not np.isfinite(rp):
            raise RuntimeError("non-finite permuted Mantel statistic")
        ge += int(rp >= rho)
    pvalue = (1.0 + ge) / (MANTEL_PERMUTATIONS + 1.0)
    return {
        "rho": float(rho),
        "p_one_sided": float(pvalue),
        "permutations": MANTEL_PERMUTATIONS,
        "eligible": bool(rho > 0.0 and pvalue < MANTEL_ALPHA),
    }


def fetch_partner_sequence(pdb_id: str, entity_id: str) -> str:
    url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}"
    with urllib.request.urlopen(url, timeout=30) as r:
        obj = json.load(r)
    seq = "".join(str(obj["entity_poly"]["pdbx_seq_one_letter_code_can"]).split()).upper()
    if not seq or any(c not in "ACDEFGHIKLMNPQRSTVWYX" for c in seq):
        raise RuntimeError(f"invalid RCSB sequence for {pdb_id}/{entity_id}")
    return seq


def sequence_bundle() -> tuple[dict[str, str], dict[str, dict]]:
    seqs: dict[str, str] = {}; meta: dict[str, dict] = {}
    for assay in ASSAYS:
        pdb, entity = RCSB_ENTITIES[assay]
        seq = fetch_partner_sequence(pdb, entity)
        seqs[assay] = seq
        meta[assay] = {"pdb": pdb, "polymer_entity": entity, "length": len(seq),
                       "sha256": hashlib.sha256(seq.encode("ascii")).hexdigest()}
    return seqs, meta


def centered_mse(source: np.ndarray, target_cal: np.ndarray, cal: np.ndarray) -> np.ndarray:
    src = np.asarray(source[:, cal], dtype=float); tgt = np.asarray(target_cal, dtype=float)
    src = src - src.mean(axis=1, keepdims=True); tgt = tgt - tgt.mean()
    return np.mean((src - tgt[None, :]) ** 2, axis=1)


def stable_softmax(z: np.ndarray) -> np.ndarray:
    z = np.asarray(z, dtype=float); z -= np.max(z)
    w = np.exp(z); return w / w.sum()


def predict_sact(candidate, source: np.ndarray, target_cal: np.ndarray, cal: np.ndarray,
                 target_global: int, source_global: list[int], seqdist: np.ndarray) -> np.ndarray:
    tau, beta = map(float, candidate)
    dcal = centered_mse(source, target_cal, cal)
    dseq = seqdist[target_global, np.asarray(source_global, dtype=int)]
    pred = stable_softmax(-dcal / tau - beta * dseq) @ np.asarray(source, dtype=float)
    if pred.shape != (EXPECTED,) or not np.isfinite(pred).all():
        raise RuntimeError("invalid SACT prediction")
    return pred


def sact_inner_score(candidate, outer_train: list[int], Y: np.ndarray, seqdist: np.ndarray) -> float:
    vals = []
    for pseudo in outer_train:
        src_idx = [i for i in outer_train if i != pseudo]
        src = Y[src_idx]; target = Y[pseudo]
        cal = v28.variance_probes(src, BUDGET); ev = v28.complement(EXPECTED, cal)
        pred = predict_sact(candidate, src, target[cal], cal, pseudo, src_idx, seqdist)
        vals.append(v28.spearman(target[ev], pred[ev]))
    return float(np.mean(vals))


def choose_sact(outer_train: list[int], Y: np.ndarray, seqdist: np.ndarray):
    scored = [(sact_inner_score(c, outer_train, Y, seqdist), order, c)
              for order, c in enumerate(SACT_CANDIDATES)]
    scored.sort(key=lambda x: (-x[0], x[1]))
    return scored[0][2], [
        {"tau": float(c[0]), "beta": float(c[1]), "inner_macro_spearman": float(s)}
        for s, _, c in scored
    ]


def main() -> None:
    ap = argparse.ArgumentParser(); ap.add_argument("--table5", required=True); ap.add_argument("--output", required=True)
    args = ap.parse_args()
    keys, Y, pair_equal = v28t5.load_table5(Path(args.table5))
    if Y.shape != (6, EXPECTED):
        raise RuntimeError("KRAS frozen geometry changed")

    seqs, seq_meta = sequence_bundle(); seqdist = sequence_distance_matrix(ASSAYS, seqs)
    if seqdist.shape != (6, 6) or not np.isfinite(seqdist).all():
        raise RuntimeError("invalid KRAS sequence-distance matrix")

    ra_sp, ac_sp, sa_sp = [], [], []; folds = {}; exact_fallback = True
    for held in range(6):
        outer_train = [i for i in range(6) if i != held]
        src = Y[outer_train]; target = Y[held]
        gate = mantel_regime_gate(seqdist[np.ix_(outer_train, outer_train)], src, SEED + held)
        ac_choice, ac_rank = v28.choose_expert(src); sa_choice, sa_rank = choose_sact(outer_train, Y, seqdist)
        ac_inner = float(ac_rank[0]["inner_macro_spearman"]); sa_inner = float(sa_rank[0]["inner_macro_spearman"])
        family = "SACT" if gate["eligible"] and sa_inner > ac_inner else "ACST"
        cal = v28.variance_probes(src, BUDGET); ev = v28.complement(EXPECTED, cal)
        if len(cal) != BUDGET or len(ev) != EVAL or set(cal.tolist()) & set(ev.tolist()):
            raise RuntimeError("KRAS access geometry changed")
        p_ac = v28.predict_profile(src, target[cal], cal, ac_choice)
        p_sa = predict_sact(sa_choice, src, target[cal], cal, held, outer_train, seqdist)
        p_ra = p_sa if family == "SACT" else p_ac
        if family == "ACST": exact_fallback &= bool(np.array_equal(p_ra, p_ac))
        s_ra = v28.spearman(target[ev], p_ra[ev]); s_ac = v28.spearman(target[ev], p_ac[ev]); s_sa = v28.spearman(target[ev], p_sa[ev])
        ra_sp.append(s_ra); ac_sp.append(s_ac); sa_sp.append(s_sa)
        folds[ASSAYS[held]] = {
            "held_out_index": held, "gate": gate, "selected_family": family,
            "acst_choice": {"kind": ac_choice.kind, "parameter": float(ac_choice.parameter)},
            "sact_choice": {"tau": float(sa_choice[0]), "beta": float(sa_choice[1])},
            "acst_inner_best": ac_inner, "sact_inner_best": sa_inner,
            "n_calibration": int(len(cal)), "n_evaluation": int(len(ev)),
            "RA_SACT_spearman": float(s_ra), "ACST_spearman": float(s_ac), "SACT_spearman": float(s_sa),
            "RA_equals_ACST": bool(np.array_equal(p_ra, p_ac)),
        }
        print(f"KRAS held={ASSAYS[held]} gate={gate} family={family} RA={s_ra:.6f} ACST={s_ac:.6f} SACT={s_sa:.6f}", flush=True)

    ra = np.asarray(ra_sp); ac = np.asarray(ac_sp); sa = np.asarray(sa_sp); rng = np.random.default_rng(SEED)
    result = {
        "schema_version": 1, "status": "V49_KRAS_RETROSPECTIVE_COMPLETE",
        "scientific_status": "retrospective_third_family_stress_test_not_pristine_external_validation",
        "candidate": "V49 RA-SACT", "novelty_claim": "NONE", "protected_holdout_opened": False, "posthoc_tuning": False,
        "source": {"table5_sha256": v28t5.SHA, "filter": "ddG_conf == 1; WT excluded", "partners": list(ASSAYS),
                   "n_common_high_confidence_mutations": EXPECTED, "calibration_per_partner": BUDGET, "evaluation_per_partner": EVAL},
        "partner_sequence_provenance": seq_meta, "partner_sequence_distance_matrix": seqdist.tolist(),
        "integrity": {"pair_exact_equal_counts": pair_equal, "zero_calibration_evaluation_overlap": True, "protected_holdout_sealed": True},
        "folds": folds,
        "aggregate": {"RA_SACT_macro_spearman": float(ra.mean()), "ACST_macro_spearman": float(ac.mean()),
                      "always_SACT_macro_spearman": float(sa.mean()), "RA_SACT_minus_ACST": float((ra-ac).mean()),
                      "always_SACT_minus_ACST": float((sa-ac).mean()),
                      "gate_eligible_folds": int(sum(bool(x["gate"]["eligible"]) for x in folds.values())),
                      "sequence_selected_folds": int(sum(x["selected_family"] == "SACT" for x in folds.values())),
                      "RA_exact_ACST_on_all_fallback_folds": bool(exact_fallback), "RA_beats_ACST_targets": int(np.sum(ra > ac))},
        "bootstrap": {"RA_SACT": v28.bootstrap(ra, rng), "RA_SACT_minus_ACST": v28.bootstrap(ra-ac, rng),
                      "always_SACT_minus_ACST": v28.bootstrap(sa-ac, rng)},
        "interpretation_constraint": "Preserve as retrospective evidence only; KRAS was present in project history before V49 and this result cannot certify pristine independent validation.",
    }
    out = Path(args.output); out.parent.mkdir(parents=True, exist_ok=True); out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"status": result["status"], "aggregate": result["aggregate"], "bootstrap": result["bootstrap"]}, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
