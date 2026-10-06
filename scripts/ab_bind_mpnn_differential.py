"""Blind official ProteinMPNN log-odds for frozen AB-Bind paired mutations."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path

import gemmi
import numpy as np
import torch

from ab_bind_paired_structure_gate import MUT, REF, fetch


ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
MPNN_SOURCE = "74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b"
MPNN_WEIGHT = "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd"


def chains(path: Path) -> dict:
    model = gemmi.read_structure(str(path))[0]
    result = {}
    for chain in model:
        records = []
        for residue in chain:
            aa = gemmi.find_tabulated_residue(residue.name).one_letter_code
            if aa not in ALPHABET:
                continue
            xyz = {}
            for atom in residue:
                if atom.name in {"N", "CA", "C", "O"} and str(atom.altloc) in ("\x00", " ", "A"):
                    xyz[atom.name] = [atom.pos.x, atom.pos.y, atom.pos.z]
            if len(xyz) == 4:
                key = (chain.name, residue.seqid.num, str(residue.seqid.icode).strip().upper())
                records.append((key, aa, xyz))
        if records:
            if chain.name in result:
                raise ValueError("duplicate source chain name")
            result[chain.name] = records
    if not all(x in result for x in ("H", "L")):
        raise ValueError("complete H/L binder chains required")
    return result


def input_for(source: dict, with_target: bool, name: str) -> tuple[dict, int, int]:
    binder = source["H"] + source["L"]
    ca = np.array([r[2]["CA"] for r in binder])
    selected = {"H": source["H"], "L": source["L"]}
    target_kept = 0
    target_total = 0
    if with_target:
        for key, residues in source.items():
            if key in {"H", "L"}:
                continue
            target_total += len(residues)
            kept = [r for r in residues if np.min(np.sum((ca - np.array(r[2]["CA"])) ** 2, axis=1)) <= 20.0 ** 2]
            if kept:
                selected[key] = kept
                target_kept += len(kept)
        if target_kept < 5:
            raise ValueError("fewer than five target residues in frozen 20 A neighborhood")
    d = {"name": name, "num_of_chains": len(selected), "seq": ""}
    for key in sorted(selected):
        residues = selected[key]
        d["seq_chain_" + key] = "".join(r[1] for r in residues)
        d["coords_chain_" + key] = {
            atom + "_chain_" + key: [r[2][atom] for r in residues]
            for atom in ("N", "CA", "C", "O")
        }
        d["seq"] += d["seq_chain_" + key]
    return d, target_kept, target_total


def load_official(source: Path, weight: Path):
    for file, digest in ((source, MPNN_SOURCE), (weight, MPNN_WEIGHT)):
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"official source/weight checksum changed: {file}")
    spec = importlib.util.spec_from_file_location("official_proteinmpnn", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    weights = torch.load(weight, map_location="cpu", weights_only=True)
    model = module.ProteinMPNN(
        num_letters=21, node_features=128, edge_features=128, hidden_dim=128,
        num_encoder_layers=3, num_decoder_layers=3, k_neighbors=weights["num_edges"],
        augment_eps=0., ca_only=False,
    )
    model.load_state_dict(weights["model_state_dict"])
    return module, model.eval()


def score(model, utils, structure: dict, chain: str, site: tuple, with_target: bool, name: str):
    d, kept, total = input_for(structure, with_target, name)
    # A single queried binder chain is first; every other supplied chain is fixed.
    fixed = sorted(k for k in structure if k != chain and (k in ("H", "L") or (with_target and "seq_chain_" + k in d)))
    packed = utils.tied_featurize([d], "cpu", {name: ([chain], fixed)}, ca_only=False)
    X, S, atom_mask, _, chain_M, chain_encoding, _, _, _, _, chain_M_pos, _, residue_idx = packed[:13]
    residues = structure[chain]
    sites = [i for i, r in enumerate(residues) if r[0] == site]
    if len(sites) != 1:
        raise ValueError(f"mutation site absent/duplicated in complete binder chain: {site}")
    position = sites[0]  # queried chain is the sole masked chain, placed first
    if int(S[0, position]) != ALPHABET.index(residues[position][1]):
        raise ValueError("official featurizer residue order differs from queried binder")
    chain_M.zero_()
    chain_M[0, position] = 1
    torch.manual_seed(49317)
    randn = torch.randn_like(chain_M)
    with torch.no_grad():
        logp = model.conditional_probs(X, S, atom_mask, chain_M * chain_M_pos,
                                       residue_idx, chain_encoding, randn, backbone_only=False)
    values = logp[0, position, :20]
    values -= torch.logsumexp(values, dim=-1)
    return values.tolist(), {"target_kept": kept, "target_total_complete": total,
                             "total_complete_residues": int(atom_mask[0].sum())}


def run(geometry: dict, cache: Path, source: Path, weight: Path) -> dict:
    if geometry["protocol"] != "AB_BIND_PAIRED_TARGET_MUTATION_GATE_20261007":
        raise ValueError("not the frozen geometry aggregate")
    utils, model = load_official(source, weight)
    torch.set_num_threads(2)
    pdbs = {}
    for panel in geometry["panels"]:
        for name, digest in zip(panel["pdbs"], panel["pdb_sha256"]):
            if name not in pdbs:
                raw, actual = fetch(name + ".pdb", 3_000_000)
                if actual != digest:
                    raise ValueError("source PDB differs from frozen coordinate gate")
                path = cache / (name + ".pdb")
                path.write_bytes(raw)
                pdbs[name] = chains(path)
    rows = []
    scored = {}
    for panel in geometry["panels"]:
        a, b = panel["pdbs"]
        for case in panel["mutation_checks"]:
            if not case["wild_type_matches_both"] or not case["both_structures_have_backbone_at_site"]:
                raise ValueError("frozen mutation mapping changed")
            chain, wild, _, _, alt = MUT.fullmatch(case["mutation"]).groups()
            site = tuple(case["site"])
            member = {}
            for pdb in (a, b):
                member[pdb] = {}
                for context in ("binder", "complex"):
                    key = (pdb, chain, site, context)
                    if key not in scored:
                        scored[key] = score(model, utils, pdbs[pdb], chain, site,
                                            context == "complex", pdb + "_" + chain + "_" + context)
                    values, meta = scored[key]
                    member[pdb][context] = {
                        "logp20": values, "log_odds_mut_wt": values[ALPHABET.index(alt)] - values[ALPHABET.index(wild)],
                        **meta,
                    }
            rows.append({"pdbs": [a, b], "mutation": case["mutation"], "site": case["site"],
                         "scoring": member})
    if len(rows) != 51:
        raise ValueError("expected all 51 mutation keys")
    return {"protocol": "AB_BIND_OFFICIAL_MPNN_DIFFERENTIAL_FREEZE_20261007",
            "source_revision": REF, "proteinmpnn_source_sha256": MPNN_SOURCE,
            "proteinmpnn_checkpoint_sha256": MPNN_WEIGHT,
            "n_mutation_pairs": len(rows), "n_unique_context_site_scores": len(scored),
            "assay_outcomes_read": False, "rows": rows}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--geometry", type=Path, required=True)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--weight", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    result = run(json.loads(args.geometry.read_text()), args.cache, args.source, args.weight)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
