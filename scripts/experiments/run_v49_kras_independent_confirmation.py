#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import io
import json
import math
import re
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V49_PATH = HERE / "run_v49_regime_adaptive_selector.py"
spec = importlib.util.spec_from_file_location("v49_frozen", V49_PATH)
v49 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v49)

CONTEXTS = ["K27", "K55", "PIK3CG", "RAF1", "SOS1", "RALGDS"]
SOURCES = np.asarray([0, 1, 2, 3, 4], dtype=int)
TARGET_INDEX = 5
TARGET = "RALGDS"
MANTEL_SEED = 20261010
BOOTSTRAP_SEED = 20261011
BOOTSTRAP_REPLICATES = 20_000
MIN_SHARED_MUTATIONS = 3_000

URNS = {
    "K55": "urn:mavedb:00000115-a-1",
    "K27": "urn:mavedb:00000115-a-2",
    "SOS1": "urn:mavedb:00000115-a-3",
    "PIK3CG": "urn:mavedb:00000115-a-4",
    "RALGDS": "urn:mavedb:00000115-a-5",
    "RAF1": "urn:mavedb:00000115-a-6",
}

PDBS = {
    "RAF1": "6VJJ",
    "PIK3CG": "1HE8",
    "RALGDS": "1LFD",
    "SOS1": "1NVW",
    "K27": "5O2S",
    "K55": "5O2T",
}

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
HGVS_SINGLE = re.compile(r"^p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?$")
AA_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")
USER_AGENT = "v49-ra-sact-independent-confirmation/1.0"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def fetch_bytes(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as response:
        return response.read()


def recursively_collect_reference_sequences(obj) -> list[str]:
    found: list[str] = []
    if isinstance(obj, dict):
        for value in obj.values():
            found.extend(recursively_collect_reference_sequences(value))
    elif isinstance(obj, list):
        for value in obj:
            found.extend(recursively_collect_reference_sequences(value))
    elif isinstance(obj, str):
        seq = "".join(obj.split()).upper()
        if len(seq) == 188 and set(seq) <= AA_ALPHABET:
            found.append(seq)
    return found


def parse_score_csv(payload: bytes) -> dict[tuple[int, str, str], float]:
    text = payload.decode("utf-8-sig")
    reader = csv.DictReader(io.StringIO(text))
    if reader.fieldnames is None or "hgvs_pro" not in reader.fieldnames or "score" not in reader.fieldnames:
        raise RuntimeError(f"unexpected MaveDB score columns: {reader.fieldnames}")
    out: dict[tuple[int, str, str], float] = {}
    for row in reader:
        hgvs = (row.get("hgvs_pro") or "").strip()
        match = HGVS_SINGLE.match(hgvs)
        if not match:
            continue
        ref3, pos_s, alt3 = match.groups()
        if ref3 not in AA3 or alt3 not in AA3:
            continue
        ref = AA3[ref3]
        alt = AA3[alt3]
        if ref == alt:
            continue
        try:
            score = float((row.get("score") or "").strip())
        except ValueError:
            continue
        if not math.isfinite(score):
            continue
        key = (int(pos_s), ref, alt)
        if key in out:
            raise RuntimeError(f"duplicate canonical protein substitution: {key}")
        out[key] = score
    return out


def parse_fasta(payload: bytes) -> list[tuple[str, str]]:
    text = payload.decode("utf-8")
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq_parts: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq_parts).upper()))
            header = line[1:]
            seq_parts = []
        else:
            if header is None:
                raise RuntimeError("FASTA sequence before header")
            seq_parts.append("".join(line.split()))
    if header is not None:
        records.append((header, "".join(seq_parts).upper()))
    if not records:
        raise RuntimeError("empty FASTA")
    return records


def is_ras_like_header(header: str) -> bool:
    h = header.lower()
    tokens = (
        "gtpase",
        "kras",
        "k-ras",
        "h-ras",
        "hras",
        "n-ras",
        "nras",
        "ras-related",
        "rap-1",
        "rap1",
    )
    return any(token in h for token in tokens)


def partner_representation(payload: bytes) -> tuple[str, dict]:
    records = parse_fasta(payload)
    candidates: dict[str, list[str]] = {}
    for header, seq in records:
        if is_ras_like_header(header):
            continue
        if not seq or not set(seq) <= AA_ALPHABET:
            continue
        candidates.setdefault(seq, []).append(header)
    if not candidates:
        raise RuntimeError("no non-Ras protein sequence remained in PDB FASTA")
    unique = sorted(candidates, key=lambda seq: hashlib.sha256(seq.encode()).hexdigest())
    representation = "".join(unique)
    return representation, {
        "n_fasta_records": len(records),
        "n_unique_partner_sequences": len(unique),
        "unique_partner_sequence_lengths": [len(x) for x in unique],
        "unique_partner_sequence_sha256": [hashlib.sha256(x.encode()).hexdigest() for x in unique],
        "representation_length": len(representation),
        "representation_sha256": hashlib.sha256(representation.encode()).hexdigest(),
    }


def block_bootstrap_spearman(
    observed: np.ndarray,
    prediction: np.ndarray,
    positions: np.ndarray,
    replicates: int,
    seed: int,
) -> dict:
    observed = np.asarray(observed, dtype=float)
    prediction = np.asarray(prediction, dtype=float)
    positions = np.asarray(positions, dtype=int)
    unique_positions = np.unique(positions)
    blocks = {int(p): np.flatnonzero(positions == p) for p in unique_positions}
    rng = np.random.default_rng(int(seed))
    vals = np.empty(int(replicates), dtype=float)
    for b in range(int(replicates)):
        sampled = rng.choice(unique_positions, size=len(unique_positions), replace=True)
        idx = np.concatenate([blocks[int(p)] for p in sampled])
        vals[b] = v49.v36.v.spearman(observed[idx], prediction[idx])
    vals = vals[np.isfinite(vals)]
    if len(vals) < int(replicates * 0.99):
        raise RuntimeError("too many non-finite bootstrap replicates")
    return {
        "replicates_requested": int(replicates),
        "replicates_finite": int(len(vals)),
        "seed": int(seed),
        "mean": float(vals.mean()),
        "ci95": [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))],
    }


def block_bootstrap_delta(
    observed: np.ndarray,
    pred_a: np.ndarray,
    pred_b: np.ndarray,
    positions: np.ndarray,
    replicates: int,
    seed: int,
) -> dict:
    observed = np.asarray(observed, dtype=float)
    pred_a = np.asarray(pred_a, dtype=float)
    pred_b = np.asarray(pred_b, dtype=float)
    positions = np.asarray(positions, dtype=int)
    unique_positions = np.unique(positions)
    blocks = {int(p): np.flatnonzero(positions == p) for p in unique_positions}
    if np.array_equal(pred_a, pred_b):
        return {
            "replicates_requested": int(replicates),
            "replicates_finite": int(replicates),
            "seed": int(seed),
            "mean": 0.0,
            "ci95": [0.0, 0.0],
            "exact_prediction_equality": True,
        }
    rng = np.random.default_rng(int(seed))
    vals = np.empty(int(replicates), dtype=float)
    for b in range(int(replicates)):
        sampled = rng.choice(unique_positions, size=len(unique_positions), replace=True)
        idx = np.concatenate([blocks[int(p)] for p in sampled])
        vals[b] = (
            v49.v36.v.spearman(observed[idx], pred_a[idx])
            - v49.v36.v.spearman(observed[idx], pred_b[idx])
        )
    vals = vals[np.isfinite(vals)]
    if len(vals) < int(replicates * 0.99):
        raise RuntimeError("too many non-finite paired bootstrap replicates")
    return {
        "replicates_requested": int(replicates),
        "replicates_finite": int(len(vals)),
        "seed": int(seed),
        "mean": float(vals.mean()),
        "ci95": [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))],
        "exact_prediction_equality": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    score_tables: dict[str, dict[tuple[int, str, str], float]] = {}
    score_hashes: dict[str, str] = {}
    metadata_hashes: dict[str, str] = {}
    reference_sequences: dict[str, str] = {}
    metadata_variant_counts: dict[str, int | None] = {}

    for context in CONTEXTS:
        urn = URNS[context]
        meta_url = f"https://api.mavedb.org/api/v1/score-sets/{urn}"
        scores_url = f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores"
        meta_payload = fetch_bytes(meta_url)
        score_payload = fetch_bytes(scores_url)
        metadata_hashes[context] = sha256_bytes(meta_payload)
        score_hashes[context] = sha256_bytes(score_payload)
        meta = json.loads(meta_payload.decode("utf-8"))
        metadata_variant_counts[context] = meta.get("numVariants")
        seqs = recursively_collect_reference_sequences(meta)
        seqs = sorted(set(seqs))
        if len(seqs) != 1:
            raise RuntimeError(f"could not resolve exactly one 188-aa reference for {context}: {len(seqs)}")
        reference_sequences[context] = seqs[0]
        score_tables[context] = parse_score_csv(score_payload)

    if len(set(reference_sequences.values())) != 1:
        raise RuntimeError("MaveDB score sets do not share one exact 188-aa reference")

    shared = set(score_tables[CONTEXTS[0]])
    for context in CONTEXTS[1:]:
        shared &= set(score_tables[context])
    keys = sorted(shared, key=lambda x: (x[0], x[1], x[2]))
    if len(keys) < MIN_SHARED_MUTATIONS:
        raise RuntimeError(f"insufficient exact shared mutation intersection: {len(keys)}")

    key_serialization = "\n".join(f"{p}:{r}>{a}" for p, r, a in keys).encode("utf-8")
    key_hash = sha256_bytes(key_serialization)

    Y = np.asarray(
        [[score_tables[context][key] for key in keys] for context in CONTEXTS],
        dtype=np.float64,
    )
    if Y.shape != (6, len(keys)) or not np.isfinite(Y).all():
        raise RuntimeError("invalid KRAS six-context matrix")

    partner_sequences: dict[str, str] = {}
    fasta_hashes: dict[str, str] = {}
    partner_sequence_meta: dict[str, dict] = {}
    for context in CONTEXTS:
        pdb = PDBS[context]
        payload = fetch_bytes(f"https://www.rcsb.org/fasta/entry/{pdb}/display")
        fasta_hashes[context] = sha256_bytes(payload)
        seq, meta = partner_representation(payload)
        partner_sequences[context] = seq
        partner_sequence_meta[context] = {"pdb": pdb, **meta}

    seqdist = v49.v36.sequence_distance_matrix(CONTEXTS, partner_sequences)
    if seqdist.shape != (6, 6) or not np.isfinite(seqdist).all():
        raise RuntimeError("invalid KRAS partner sequence-distance matrix")

    gate = v49.mantel_regime_gate(
        seqdist[np.ix_(SOURCES, SOURCES)],
        Y[SOURCES],
        seed=MANTEL_SEED,
        permutations=v49.MANTEL_PERMUTATIONS,
    )
    acst_choice, acst_rank = v49.v25.choose_simple(SOURCES, Y)
    sact_choice, sact_rank = v49.v36.choose_sact(SOURCES, Y, seqdist)
    chosen = v49.choose_union(gate, acst_choice, acst_rank, sact_choice, sact_rank)

    ctx = v49.v25.simple_context(Y, SOURCES)
    if len(ctx["anchors"]) != 12:
        raise RuntimeError(f"frozen 12-anchor budget violated: {len(ctx['anchors'])}")
    eval_idx = np.asarray(ctx["eval_idx"], dtype=int)
    anchor_idx = np.asarray(ctx["anchors"], dtype=int)
    if set(anchor_idx.tolist()) & set(eval_idx.tolist()):
        raise RuntimeError("target calibration/evaluation overlap")
    if len(eval_idx) != len(keys) - 12:
        raise RuntimeError("unexpected target evaluation size")

    target_vec = Y[TARGET_INDEX]
    pred_acst = v49.v25.predict_simple(acst_choice, Y, target_vec, ctx)
    pred_sact = v49.v36.predict_sact(sact_choice, Y, TARGET_INDEX, ctx, seqdist)
    if chosen["family"] == "SACT":
        pred_ra = pred_sact
    elif chosen["family"] == "ACST":
        pred_ra = pred_acst
    else:
        raise RuntimeError(f"unexpected chosen family: {chosen}")

    obs = target_vec[eval_idx]
    ra_eval = np.asarray(pred_ra[eval_idx], dtype=float)
    acst_eval = np.asarray(pred_acst[eval_idx], dtype=float)
    sact_eval = np.asarray(pred_sact[eval_idx], dtype=float)
    metrics_ra = v49.v36.v.metrics(obs, ra_eval)
    metrics_acst = v49.v36.v.metrics(obs, acst_eval)
    metrics_sact = v49.v36.v.metrics(obs, sact_eval)
    positions = np.asarray([keys[int(i)][0] for i in eval_idx], dtype=int)

    ra_boot = block_bootstrap_spearman(
        obs, ra_eval, positions, BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED
    )
    delta_boot = block_bootstrap_delta(
        obs, ra_eval, acst_eval, positions, BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED
    )

    exact_ra_acst = bool(np.array_equal(ra_eval, acst_eval))
    if not gate["eligible"] and not exact_ra_acst:
        raise RuntimeError("gate-ineligible V49 must return ACST exactly")

    result = {
        "schema_version": 1,
        "status": "KRAS_V49_INDEPENDENT_CONFIRMATION_COMPLETE",
        "candidate": "V49 RA-SACT independent KRAS multi-partner confirmation",
        "preregistration": "docs/V49_KRAS_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md",
        "preoutcome_amendments": [
            "docs/V49_KRAS_PREREGISTRATION_PREOUTCOME_AMENDMENT_20261011.md",
            "docs/V49_KRAS_PREREGISTRATION_PREOUTCOME_ORDER_AMENDMENT_20261011.md",
        ],
        "architecture_changed": False,
        "posthoc_tuning": False,
        "protected_holdout_opened": False,
        "target": TARGET,
        "contexts_in_frozen_order": CONTEXTS,
        "source_contexts": [CONTEXTS[i] for i in SOURCES],
        "qualification": {
            "passed": True,
            "shared_reference_length": len(next(iter(reference_sequences.values()))),
            "shared_mutations": len(keys),
            "minimum_required_shared_mutations": MIN_SHARED_MUTATIONS,
            "calibration_mutations": len(anchor_idx),
            "evaluation_mutations": len(eval_idx),
            "evaluation_positions": int(len(np.unique(positions))),
            "metadata_variant_counts": metadata_variant_counts,
        },
        "provenance": {
            "mavedb_urns": URNS,
            "mavedb_metadata_sha256": metadata_hashes,
            "mavedb_score_csv_sha256": score_hashes,
            "pdbs": PDBS,
            "rcsb_fasta_sha256": fasta_hashes,
            "partner_sequence_metadata": partner_sequence_meta,
            "shared_mutation_key_sha256": key_hash,
        },
        "gate": gate,
        "acst_choice": {"kind": acst_choice[0], "parameter": acst_choice[1]},
        "sact_choice": {"tau": sact_choice[0], "beta": sact_choice[1]},
        "chosen": chosen,
        "inner": {
            "acst_best_macro_spearman": float(acst_rank[0]["inner_macro_spearman"]),
            "sact_best_macro_spearman": float(sact_rank[0]["inner_macro_spearman"]),
        },
        "anchors": [
            {"feature_index": int(i), "position": int(keys[int(i)][0]), "ref": keys[int(i)][1], "alt": keys[int(i)][2]}
            for i in anchor_idx
        ],
        "metrics": {
            "RA_SACT": {k: float(v) for k, v in metrics_ra.items()},
            "ACST": {k: float(v) for k, v in metrics_acst.items()},
            "SACT": {k: float(v) for k, v in metrics_sact.items()},
            "RA_SACT_minus_ACST_spearman": float(metrics_ra["spearman"] - metrics_acst["spearman"]),
        },
        "bootstrap": {
            "RA_SACT_spearman": ra_boot,
            "RA_SACT_minus_ACST_spearman": delta_boot,
        },
        "exact_RA_equals_ACST": exact_ra_acst,
        "interpretation": (
            "independent fallback/protection confirmation"
            if not gate["eligible"] and exact_ra_acst
            else "independent sequence-aware branch confirmation"
            if chosen["family"] == "SACT"
            else "independent conservative ACST selection after eligible gate"
        ),
    }

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "qualification": result["qualification"],
        "gate": gate,
        "chosen": chosen,
        "acst_choice": result["acst_choice"],
        "sact_choice": result["sact_choice"],
        "inner": result["inner"],
        "metrics": result["metrics"],
        "bootstrap": result["bootstrap"],
        "exact_RA_equals_ACST": exact_ra_acst,
        "interpretation": result["interpretation"],
    }, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
