#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import openpyxl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


v49 = _load("v49_frozen_cyclin_confirmation", HERE / "run_v49_regime_adaptive_selector.py")
probe = _load("v49_cyclin_probe", ROOT / "scripts" / "research_audit" / "probe_v49_cyclin_scaper_workbook.py")

CONTEXTS = ["A1", "A2", "B1", "B2", "D1", "D2", "D3", "E1", "E2", "F", "B3"]
TARGET = "B3"
TARGET_INDEX = 10
SOURCES = np.asarray(list(range(10)), dtype=int)
MIN_SHARED = 180
MANTEL_SEED = 20261010
BOOTSTRAP_SEED = 20261011
BOOTSTRAP_REPLICATES = 20_000
EXPECTED_WORKBOOK_SHA256 = "ba82948a298f2980cac41cc1c051dc9113938e2383a2d768dbcf810bf450a6da"
EXPECTED_WORKBOOK_NAME = "41467_2025_62765_MOESM6_ESM.xlsx"
USER_AGENT = "v49-ra-sact-cyclin-confirmation/1.0"
AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

GENES = {
    "A1": "CCNA1",
    "A2": "CCNA2",
    "B1": "CCNB1",
    "B2": "CCNB2",
    "D1": "CCND1",
    "D2": "CCND2",
    "D3": "CCND3",
    "E1": "CCNE1",
    "E2": "CCNE2",
    "F": "CCNF",
    "B3": "CCNB3",
}

SCORE_COLUMNS = {ctx: f"Cyclin{ctx}_SIMBA_score" for ctx in CONTEXTS}


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as response:
        return json.loads(response.read().decode("utf-8"))


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def abort_result(output: Path, reason: str, details: dict) -> dict:
    result = {
        "schema_version": 1,
        "status": "CYCLIN_SCAPER_CONFIRMATION_ABORT_INTEGRITY",
        "candidate": "V49 RA-SACT cyclin/SCAPER independent confirmation",
        "preregistration": "docs/V49_CYCLIN_SCAPER_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md",
        "reason": reason,
        "details": details,
        "outer_target_scored": False,
        "architecture_changed": False,
        "posthoc_tuning": False,
        "protected_holdout_opened": False,
        "threshold_relaxed_after_result": False,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2, sort_keys=True), flush=True)
    return result


def resolve_workbook() -> tuple[bytes, dict]:
    prefixes, version_listing = probe.list_article_versions()
    prefix = probe.choose_article_version(prefixes)
    keys, object_listing = probe.list_article_keys(prefix)
    payload, source = probe.resolve_supp_data4(prefix, keys)
    digest = hashlib.sha256(payload).hexdigest()
    if digest != EXPECTED_WORKBOOK_SHA256:
        raise RuntimeError(f"frozen Supplementary Data 4 hash changed: {digest}")
    if source["selected_workbook_name"] != EXPECTED_WORKBOOK_NAME:
        raise RuntimeError(f"frozen Supplementary Data 4 filename changed: {source['selected_workbook_name']}")
    return payload, {
        "pmcid": probe.PMCID,
        "article_prefixes": prefixes,
        "article_prefix": prefix,
        "workbook_name": source["selected_workbook_name"],
        "workbook_sha256": digest,
        "workbook_bytes": len(payload),
        "version_listing_sha256": version_listing["sha256"],
        "object_listing_sha256": object_listing["sha256"],
        "jats_mapping": source["jats_mapping"],
    }


def finite_float(value) -> float | None:
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    return out if math.isfinite(out) else None


def parse_scaper_matrix(payload: bytes) -> tuple[np.ndarray, list[dict], dict]:
    path = Path("/tmp/v49_cyclin_scaper_data4.xlsx")
    path.write_bytes(payload)
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    if "libraries combined" not in wb.sheetnames:
        raise RuntimeError(f"missing frozen 'libraries combined' sheet: {wb.sheetnames}")
    ws = wb["libraries combined"]
    rows = ws.iter_rows(values_only=True)
    header = [str(x).strip() if x is not None else "" for x in next(rows)]
    col = {name: i for i, name in enumerate(header)}
    required = ["peptide", "protein", "Design_Category", "notes_re_parent_source_match", *SCORE_COLUMNS.values()]
    missing = [x for x in required if x not in col]
    if missing:
        raise RuntimeError(f"missing frozen cyclin columns: {missing}")

    records: dict[tuple[int, str, str], tuple[list[float], str]] = {}
    all_scaper_dms_rows = 0
    single_substitution_rows = 0
    finite_complete_rows = 0
    parent_hashes = set()
    parent_lengths = set()

    for row in rows:
        protein = str(row[col["protein"]] or "").strip().upper()
        category = str(row[col["Design_Category"]] or "").strip().upper()
        if protein != "SCAPER" or category != "DMS":
            continue
        all_scaper_dms_rows += 1
        peptide = str(row[col["peptide"]] or "").strip().upper()
        parent = str(row[col["notes_re_parent_source_match"]] or "").strip().upper()
        if not peptide or not parent or len(peptide) != len(parent):
            continue
        if not set(peptide) <= AA or not set(parent) <= AA:
            continue
        diffs = [(i, parent[i], peptide[i]) for i in range(len(parent)) if peptide[i] != parent[i]]
        if len(diffs) != 1:
            continue
        single_substitution_rows += 1
        pos0, ref, alt = diffs[0]
        if ref == alt:
            continue
        scores = [finite_float(row[col[SCORE_COLUMNS[ctx]]]) for ctx in CONTEXTS]
        if any(x is None for x in scores):
            continue
        finite_complete_rows += 1
        key = (pos0 + 1, ref, alt)
        if key in records:
            raise RuntimeError(f"duplicate complete SCAPER substitution in combined table: position={pos0 + 1}")
        parent_hashes.add(sha256_text(parent))
        parent_lengths.add(len(parent))
        records[key] = ([float(x) for x in scores if x is not None], parent)

    keys = sorted(records, key=lambda x: (x[0], x[1], x[2]))
    if not keys:
        return np.empty((len(CONTEXTS), 0), dtype=float), [], {
            "all_scaper_dms_rows": all_scaper_dms_rows,
            "single_substitution_rows": single_substitution_rows,
            "finite_complete_rows": finite_complete_rows,
            "unique_parent_hashes": sorted(parent_hashes),
            "unique_parent_lengths": sorted(parent_lengths),
        }
    Y = np.asarray([[records[key][0][i] for key in keys] for i in range(len(CONTEXTS))], dtype=np.float64)
    features = [{"position": int(k[0]), "ref": k[1], "alt": k[2]} for k in keys]
    return Y, features, {
        "all_scaper_dms_rows": all_scaper_dms_rows,
        "single_substitution_rows": single_substitution_rows,
        "finite_complete_rows": finite_complete_rows,
        "unique_parent_hashes": sorted(parent_hashes),
        "unique_parent_lengths": sorted(parent_lengths),
    }


def fetch_uniprot_canonical(gene: str) -> tuple[str, dict]:
    query = f"(gene_exact:{gene}) AND (organism_id:9606) AND (reviewed:true)"
    params = urllib.parse.urlencode({
        "query": query,
        "format": "json",
        "fields": "accession,gene_names,length,sequence",
        "size": 10,
    })
    url = f"https://rest.uniprot.org/uniprotkb/search?{params}"
    payload = fetch_json(url)
    results = payload.get("results", [])
    exact = []
    for record in results:
        genes = []
        for g in record.get("genes", []) or []:
            name = ((g or {}).get("geneName") or {}).get("value")
            if name:
                genes.append(str(name))
        if gene in genes:
            exact.append(record)
    if len(exact) != 1:
        raise RuntimeError(f"expected exactly one reviewed human UniProt record for {gene}, got {len(exact)}")
    record = exact[0]
    seq = str((record.get("sequence") or {}).get("value") or "").strip().upper()
    if not seq or not set(seq) <= AA:
        raise RuntimeError(f"invalid canonical UniProt sequence for {gene}")
    return seq, {
        "gene": gene,
        "accession": str(record.get("primaryAccession")),
        "length": len(seq),
        "sha256": sha256_text(seq),
        "query_url_sha256": sha256_text(url),
    }


def mutation_bootstrap(observed: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray | None, reps: int, seed: int) -> dict:
    obs = np.asarray(observed, dtype=float)
    a = np.asarray(pred_a, dtype=float)
    b = None if pred_b is None else np.asarray(pred_b, dtype=float)
    rng = np.random.default_rng(seed)
    vals = np.empty(reps, dtype=float)
    for r in range(reps):
        idx = rng.integers(0, len(obs), size=len(obs))
        sa = v49.v36.v.spearman(obs[idx], a[idx])
        vals[r] = sa if b is None else sa - v49.v36.v.spearman(obs[idx], b[idx])
    vals = vals[np.isfinite(vals)]
    if len(vals) < int(0.99 * reps):
        raise RuntimeError("too many non-finite mutation bootstrap replicates")
    return {
        "replicates_requested": reps,
        "replicates_finite": len(vals),
        "seed": seed,
        "mean": float(vals.mean()),
        "ci95": [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))],
    }


def position_block_bootstrap(observed: np.ndarray, pred_a: np.ndarray, pred_b: np.ndarray | None, positions: np.ndarray, reps: int, seed: int) -> dict:
    obs = np.asarray(observed, dtype=float)
    a = np.asarray(pred_a, dtype=float)
    b = None if pred_b is None else np.asarray(pred_b, dtype=float)
    positions = np.asarray(positions, dtype=int)
    unique = np.unique(positions)
    blocks = {int(p): np.flatnonzero(positions == p) for p in unique}
    rng = np.random.default_rng(seed)
    vals = np.empty(reps, dtype=float)
    for r in range(reps):
        sampled = rng.choice(unique, size=len(unique), replace=True)
        idx = np.concatenate([blocks[int(p)] for p in sampled])
        sa = v49.v36.v.spearman(obs[idx], a[idx])
        vals[r] = sa if b is None else sa - v49.v36.v.spearman(obs[idx], b[idx])
    vals = vals[np.isfinite(vals)]
    if len(vals) < int(0.99 * reps):
        raise RuntimeError("too many non-finite position bootstrap replicates")
    return {
        "replicates_requested": reps,
        "replicates_finite": len(vals),
        "seed": seed,
        "positions": int(len(unique)),
        "mean": float(vals.mean()),
        "ci95": [float(np.quantile(vals, 0.025)), float(np.quantile(vals, 0.975))],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    output = Path(args.output)

    payload, workbook_meta = resolve_workbook()
    Y, features, parse_meta = parse_scaper_matrix(payload)
    shared = int(Y.shape[1])
    if shared < MIN_SHARED:
        abort_result(output, "insufficient all-11 finite SCAPER single-substitution intersection", {
            "minimum_required": MIN_SHARED,
            "observed": shared,
            "workbook": workbook_meta,
            "parse": parse_meta,
        })
        return
    if Y.shape[0] != 11 or not np.isfinite(Y).all():
        abort_result(output, "invalid qualified SCAPER score matrix", {
            "shape": list(Y.shape),
            "all_finite": bool(np.isfinite(Y).all()),
        })
        return

    seqs = {}
    seq_meta = {}
    try:
        for ctx in CONTEXTS:
            seq, meta = fetch_uniprot_canonical(GENES[ctx])
            seqs[ctx] = seq
            seq_meta[ctx] = meta
    except Exception as exc:
        abort_result(output, "canonical UniProt partner-sequence qualification failed", {
            "error": f"{type(exc).__name__}: {exc}",
            "resolved": seq_meta,
        })
        return

    seqdist = v49.v36.sequence_distance_matrix(CONTEXTS, seqs)
    if seqdist.shape != (11, 11) or not np.isfinite(seqdist).all():
        abort_result(output, "invalid partner sequence-distance matrix", {"shape": list(seqdist.shape)})
        return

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
    anchors = np.asarray(ctx["anchors"], dtype=int)
    eval_idx = np.asarray(ctx["eval_idx"], dtype=int)
    if len(anchors) != 12 or len(eval_idx) != shared - 12:
        raise RuntimeError("frozen 12-anchor geometry violated")
    if set(anchors.tolist()) & set(eval_idx.tolist()):
        raise RuntimeError("calibration/evaluation overlap")

    p_acst = v49.v25.predict_simple(acst_choice, Y, Y[TARGET_INDEX], ctx)
    p_sact = v49.v36.predict_sact(sact_choice, Y, TARGET_INDEX, ctx, seqdist)
    p_ra = v49.jun_prediction(chosen, Y, TARGET_INDEX, ctx, seqdist)
    exact_ra_acst = bool(np.array_equal(p_ra, p_acst))
    if not gate["eligible"] and not exact_ra_acst:
        raise RuntimeError("gate-ineligible RA-SACT did not return ACST exactly")

    obs = Y[TARGET_INDEX, eval_idx]
    ra = np.asarray(p_ra[eval_idx], dtype=float)
    acst = np.asarray(p_acst[eval_idx], dtype=float)
    sact = np.asarray(p_sact[eval_idx], dtype=float)
    m_ra = v49.v36.v.metrics(obs, ra)
    m_acst = v49.v36.v.metrics(obs, acst)
    m_sact = v49.v36.v.metrics(obs, sact)
    positions = np.asarray([features[int(i)]["position"] for i in eval_idx], dtype=int)

    b_mut_ra = mutation_bootstrap(obs, ra, None, BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED)
    b_pos_ra = position_block_bootstrap(obs, ra, None, positions, BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED)
    b_mut_delta = mutation_bootstrap(obs, ra, acst, BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED)
    b_pos_delta = position_block_bootstrap(obs, ra, acst, positions, BOOTSTRAP_REPLICATES, BOOTSTRAP_SEED)

    result = {
        "schema_version": 1,
        "status": "CYCLIN_SCAPER_V49_INDEPENDENT_CONFIRMATION_COMPLETE",
        "candidate": "V49 RA-SACT orthogonal motif-level cyclin/SCAPER independent confirmation",
        "preregistration": "docs/V49_CYCLIN_SCAPER_INDEPENDENT_CONFIRMATION_PREREGISTRATION_20261011.md",
        "architecture_changed": False,
        "posthoc_tuning": False,
        "protected_holdout_opened": False,
        "threshold_relaxed_after_result": False,
        "outer_target_scored": True,
        "target": TARGET,
        "contexts_in_frozen_order": CONTEXTS,
        "source_contexts": [CONTEXTS[int(i)] for i in SOURCES],
        "qualification": {
            "passed": True,
            "minimum_required_complete_substitutions": MIN_SHARED,
            "complete_scaper_single_substitutions": shared,
            "calibration_mutations": len(anchors),
            "evaluation_mutations": len(eval_idx),
            "evaluation_positions": int(len(np.unique(positions))),
            **parse_meta,
        },
        "provenance": {
            "workbook": workbook_meta,
            "partner_sequences": seq_meta,
            "feature_key_sha256": sha256_text("\n".join(
                f"{f['position']}:{f['ref']}>{f['alt']}" for f in features
            )),
            "representation_note": "Canonical full-length reviewed human UniProt sequences; preregistered outcome-independent proxy for assay partner constructs.",
        },
        "gate": gate,
        "acst_choice": {"kind": acst_choice[0], "parameter": float(acst_choice[1])},
        "sact_choice": {"tau": float(sact_choice[0]), "beta": float(sact_choice[1])},
        "chosen": chosen,
        "inner": {
            "acst_best_macro_spearman": float(acst_rank[0]["inner_macro_spearman"]),
            "sact_best_macro_spearman": float(sact_rank[0]["inner_macro_spearman"]),
        },
        "anchors": [
            {"feature_index": int(i), "position": int(features[int(i)]["position"])}
            for i in anchors
        ],
        "metrics": {
            "RA_SACT": {k: float(v) for k, v in m_ra.items()},
            "ACST": {k: float(v) for k, v in m_acst.items()},
            "SACT": {k: float(v) for k, v in m_sact.items()},
            "RA_SACT_minus_ACST_spearman": float(m_ra["spearman"] - m_acst["spearman"]),
        },
        "bootstrap": {
            "mutation_level_RA_SACT_spearman": b_mut_ra,
            "position_block_RA_SACT_spearman": b_pos_ra,
            "mutation_level_RA_SACT_minus_ACST_spearman": b_mut_delta,
            "position_block_RA_SACT_minus_ACST_spearman": b_pos_delta,
        },
        "exact_RA_equals_ACST": exact_ra_acst,
        "interpretation": (
            "orthogonal motif-level independent fallback/protection confirmation"
            if not gate["eligible"] and exact_ra_acst
            else "orthogonal motif-level independent sequence-aware branch confirmation"
            if chosen["family"] == "SACT"
            else "orthogonal motif-level independent conservative ACST selection after eligible gate"
        ),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": result["status"],
        "qualification": result["qualification"],
        "gate": result["gate"],
        "chosen": result["chosen"],
        "acst_choice": result["acst_choice"],
        "sact_choice": result["sact_choice"],
        "inner": result["inner"],
        "metrics": result["metrics"],
        "bootstrap": result["bootstrap"],
        "exact_RA_equals_ACST": result["exact_RA_equals_ACST"],
        "interpretation": result["interpretation"],
    }, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
