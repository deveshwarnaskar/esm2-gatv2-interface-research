"""Run the frozen V6 AbDesign ProteinMPNN baseline without reading assay outcomes.

This script consumes the outcome-stripped blind manifest produced from the pinned
AbDesign archive. It scores the same heavy-chain substitution sites with official
full-backbone ProteinMPNN v_48_020 in two information sets: H+L binder only and
H+L+A wild-type complex. No affinity/ELISA column is read here.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from collections import OrderedDict
from pathlib import Path

import torch

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA3 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
    "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
    "THR":"T","TRP":"W","TYR":"Y","VAL":"V",
}
UPSTREAM_COMMIT = "8907e6671bfbfc92303b5f79c4b5e6ce47cdef57"
SOURCE_SHA256 = "74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b"
WEIGHT_SHA256 = "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd"
ARCHIVE_SHA256 = "988ef0c28b92efe5c36fa620cb4aa48164bf3d1c78c5752e4159709dba468e32"
EXPECTED_PROTOCOL = "V6_ABDESIGN_SINGLE_TARGET_FALLBACK_BLIND_MANIFEST_20261007"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def parse_pdb(path: Path) -> dict[str, list[dict]]:
    chains: dict[str, OrderedDict[tuple[int,str], dict]] = {}
    for raw in path.read_text().splitlines():
        if not raw.startswith("ATOM") or len(raw) < 54:
            continue
        alt = raw[16].strip()
        if alt not in ("", "A"):
            continue
        resn = raw[17:20].strip().upper()
        if resn not in AA3:
            continue
        chain = raw[21].strip()
        if chain not in {"A", "H", "L"}:
            raise ValueError(f"unexpected chain {chain!r} in {path.name}")
        atom = raw[12:16].strip()
        if atom not in {"N", "CA", "C", "O"}:
            continue
        key = (int(raw[22:26]), raw[26].strip().upper())
        rec = chains.setdefault(chain, OrderedDict()).setdefault(key, {"aa": AA3[resn], "atoms": {}})
        if rec["aa"] != AA3[resn]:
            raise ValueError(f"conflicting residue identity {path.name} {chain}:{key}")
        rec["atoms"].setdefault(atom, [float(raw[30:38]), float(raw[38:46]), float(raw[46:54])])
    if set(chains) != {"A", "H", "L"}:
        raise ValueError(f"expected standardized A/H/L chains in {path.name}, got {sorted(chains)}")
    out: dict[str, list[dict]] = {}
    for chain in ("H", "L", "A"):
        out[chain] = []
        for (resnum, icode), rec in chains[chain].items():
            if set(rec["atoms"]) != {"N", "CA", "C", "O"}:
                raise ValueError(f"incomplete backbone {path.name} {chain}:{resnum}{icode}")
            out[chain].append({"key": [chain, resnum, icode], "aa": rec["aa"], "atoms": rec["atoms"]})
    return out


def entry(chains: dict[str, list[dict]], with_target: bool, name: str) -> dict:
    selected = {"H": chains["H"], "L": chains["L"]}
    if with_target:
        selected["A"] = chains["A"]
    d = {"name": name, "num_of_chains": len(selected), "seq": ""}
    # tied_featurize gets the actual masked/visible order from chain_dict below;
    # the per-chain arrays are named explicitly here.
    for chain in sorted(selected):
        residues = selected[chain]
        d[f"seq_chain_{chain}"] = "".join(r["aa"] for r in residues)
        d[f"coords_chain_{chain}"] = {
            f"{atom}_chain_{chain}": [r["atoms"][atom] for r in residues]
            for atom in ("N", "CA", "C", "O")
        }
        d["seq"] += d[f"seq_chain_{chain}"]
    return d


def load_official(source: Path, weight: Path):
    if sha256_file(source) != SOURCE_SHA256:
        raise ValueError("official ProteinMPNN source checksum changed")
    if sha256_file(weight) != WEIGHT_SHA256:
        raise ValueError("official ProteinMPNN v_48_020 checksum changed")
    spec = importlib.util.spec_from_file_location("official_proteinmpnn", source)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    checkpoint = torch.load(weight, map_location="cpu", weights_only=True)
    model = module.ProteinMPNN(
        num_letters=21, node_features=128, edge_features=128, hidden_dim=128,
        num_encoder_layers=3, num_decoder_layers=3, k_neighbors=checkpoint["num_edges"],
        augment_eps=0.0, ca_only=False,
    )
    model.load_state_dict(checkpoint["model_state_dict"])
    model.eval()
    return module, model


def score_sites(model, utils, chains: dict[str,list[dict]], site_indices: list[int], with_target: bool, name: str) -> dict[int,list[float]]:
    d = entry(chains, with_target, name)
    fixed = ["L"] + (["A"] if with_target else [])
    packed = utils.tied_featurize([d], "cpu", {name: (["H"], fixed)}, ca_only=False)
    X, S, atom_mask, _, chain_M, chain_encoding, _, _, _, _, chain_M_pos, _, residue_idx = packed[:13]
    heavy = "".join(r["aa"] for r in chains["H"])
    expected = torch.tensor([ALPHABET.index(a) for a in heavy], dtype=S.dtype)
    if not torch.equal(S[0, :len(heavy)].cpu(), expected):
        raise ValueError(f"official featurizer H-chain order changed for {name}")
    if any(i < 0 or i >= len(heavy) for i in site_indices):
        raise ValueError("site index outside H chain")
    chain_M.zero_()
    chain_M[0, site_indices] = 1
    torch.manual_seed(49317)
    randn = torch.randn_like(chain_M)
    with torch.no_grad():
        logp = model.conditional_probs(
            X, S, atom_mask, chain_M * chain_M_pos,
            residue_idx, chain_encoding, randn, backbone_only=False,
        )
    result: dict[int,list[float]] = {}
    for i in site_indices:
        values = logp[0, i, :20]
        values = values - torch.logsumexp(values, dim=-1)
        result[i] = [float(x) for x in values.cpu()]
    return result


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--archive", type=Path, required=True)
    ap.add_argument("--pdb-dir", type=Path, required=True,
                    help="exact extracted abdesign/AbDesign/conformation/wt/pdbs_refined directory")
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--weight", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    if sha256_file(args.archive) != ARCHIVE_SHA256:
        raise ValueError("pinned AbDesign archive checksum changed")
    manifest_sha = sha256_file(args.manifest)
    manifest = json.loads(args.manifest.read_text())
    if manifest.get("protocol") != EXPECTED_PROTOCOL:
        raise ValueError("not the frozen outcome-stripped AbDesign manifest")
    if manifest.get("assay_outcome_values_in_manifest") is not False:
        raise ValueError("blind manifest unexpectedly includes assay outcomes")
    if manifest["counts"] != {"antigen_sequence_clusters": 13, "pdb_complexes": 14, "rows": 658, "unique_sites": 54}:
        raise ValueError(f"blind cohort counts changed: {manifest['counts']}")

    torch.set_num_threads(2)
    utils, model = load_official(args.source, args.weight)

    rows_by_pdb: dict[str,list[dict]] = {}
    for row in manifest["rows"]:
        rows_by_pdb.setdefault(row["pdb_name"], []).append(row)
    structures: dict[str,dict[str,list[dict]]] = {}
    site_scores: list[dict] = []
    lookup: dict[tuple[str,int],dict] = {}

    for pdb in sorted(rows_by_pdb):
        path = args.pdb_dir / f"{pdb}.pdb"
        if not path.is_file():
            raise ValueError(f"missing extracted frozen PDB {path}")
        if sha256_file(path) != manifest["structures"][pdb]["sha256"]:
            raise ValueError(f"extracted PDB checksum differs from blind manifest: {pdb}")
        chains = parse_pdb(path)
        structures[pdb] = chains
        site_indices = sorted({int(r["heavy_sequence_index_zero_based"]) for r in rows_by_pdb[pdb]})
        binder = score_sites(model, utils, chains, site_indices, False, f"{pdb}_binder")
        complex_ = score_sites(model, utils, chains, site_indices, True, f"{pdb}_complex")
        for idx in site_indices:
            rec = chains["H"][idx]
            item = {
                "pdb_name": pdb,
                "chain": "H",
                "resnum": rec["key"][1],
                "icode": rec["key"][2],
                "heavy_sequence_index_zero_based": idx,
                "wt": rec["aa"],
                "binder_logp20": binder[idx],
                "complex_logp20": complex_[idx],
            }
            site_scores.append(item)
            lookup[(pdb, idx)] = item
        print(json.dumps({"pdb": pdb, "sites": len(site_indices), "status": "scored"}), flush=True)

    if len(site_scores) != 54:
        raise ValueError(f"expected 54 unique sites, got {len(site_scores)}")

    scored_rows = []
    for row in manifest["rows"]:
        idx = int(row["heavy_sequence_index_zero_based"])
        site = lookup[(row["pdb_name"], idx)]
        if site["wt"] != row["wt"]:
            raise ValueError("blind row/site WT mismatch")
        wi = ALPHABET.index(row["wt"])
        mi = ALPHABET.index(row["mut"])
        b = site["binder_logp20"][mi] - site["binder_logp20"][wi]
        c = site["complex_logp20"][mi] - site["complex_logp20"][wi]
        scored_rows.append({
            "source_index": row["source_index"],
            "row_key": row["row_key"],
            "pdb_name": row["pdb_name"],
            "chain": "H",
            "resnum": row["resnum"],
            "icode": row["icode"],
            "wt": row["wt"],
            "mut": row["mut"],
            "binder_log_odds_mut_wt": b,
            "complex_log_odds_mut_wt": c,
            "complex_minus_binder_log_odds": c - b,
        })

    result = {
        "schema_version": 1,
        "protocol": "V6_ABDESIGN_OFFICIAL_PROTEINMPNN_BLIND_20261007",
        "blind_manifest_sha256": manifest_sha,
        "abdesign_archive_sha256": ARCHIVE_SHA256,
        "official_proteinmpnn_commit": UPSTREAM_COMMIT,
        "proteinmpnn_source_sha256": SOURCE_SHA256,
        "proteinmpnn_checkpoint_sha256": WEIGHT_SHA256,
        "model": "official full-backbone ProteinMPNN v_48_020",
        "random_seed": 49317,
        "augmentation_eps": 0.0,
        "information_sets": {
            "binder": "wild-type H+L only; queried assayed H position; all other residues fixed",
            "complex": "same wild-type H+L and queried H position plus full wild-type antigen chain A fixed",
        },
        "assay_outcomes_read": False,
        "model_selection_performed": False,
        "original_validation_or_final_holdout_used": False,
        "counts": {"rows": len(scored_rows), "unique_sites": len(site_scores), "pdb_complexes": len(rows_by_pdb)},
        "site_scores": site_scores,
        "rows": scored_rows,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result["counts"], sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
