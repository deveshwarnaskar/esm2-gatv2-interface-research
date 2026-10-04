"""Transfer train-only CA docking poses onto verified experimental all-atom chains.

This is a post hoc physical feasibility audit, not model scoring or pose selection.
The deposited 1NKW coordinates must map exactly to the locked train record.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
from urllib.request import urlopen

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFParser
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from audit_train_lightdock import align, parsed
from relax_v6_pose_control import eligible_ca

SOURCE_URL = "https://files.rcsb.org/download/1nkw.cif.gz"
MAX_COMPRESSED_BYTES = 64 * 1024 * 1024


def deposited_chain(model, record):
    ids = [(int(i), str(code or "").strip()) for i, code in record["residue_ids"]]
    ca_native = np.asarray(record["backbone"], dtype=float)[:, 1, :]
    matches = []
    for chain in model:
        by_id = []
        for number, insertion in ids:
            key = (" ", number, insertion or " ")
            if key not in chain:
                break
            by_id.append(chain[key])
        residues = by_id
        mode = "residue_ids"
        if len(residues) != len(ids) or any(r.resname not in protein_letters_3to1 or "CA" not in r for r in residues) or "".join(protein_letters_3to1[r.resname] for r in residues) != record["sequence"]:
            observed = [r for r in chain if r.id[0] == " " and r.resname in protein_letters_3to1 and "CA" in r]
            sequence = "".join(protein_letters_3to1[r.resname] for r in observed)
            starts = [i for i in range(len(sequence) - len(ids) + 1)
                      if sequence.startswith(record["sequence"], i)]
            if len(starts) != 1:
                continue
            residues = observed[starts[0]:starts[0] + len(ids)]
            mode = "exact_sequence_coordinate_fallback"
        if any(r.resname not in protein_letters_3to1 or "CA" not in r for r in residues):
            continue
        seq = "".join(protein_letters_3to1[r.resname] for r in residues)
        if seq != record["sequence"]:
            continue
        ca = np.asarray([r["CA"].coord for r in residues], dtype=float)
        _, _, fitted = align(ca, ca_native)
        raw = float(np.sqrt(np.mean(np.sum((ca - ca_native) ** 2, axis=1))))
        heavy = np.asarray([a.coord for r in residues for a in r if a.element.upper() not in {"H", "D"}], dtype=float)
        q = {"chain": chain.id, "mapping_mode": mode, "residues": len(residues), "heavy_atoms": len(heavy),
             "backbone_complete_fraction": sum(all(x in r for x in ("N", "CA", "C")) for r in residues) / len(residues),
             "median_heavy_atoms_per_residue": float(np.median([sum(a.element.upper() not in {"H", "D"} for a in r) for r in residues])),
             "raw_ca_rmsd": raw, "aligned_ca_rmsd": fitted}
        matches.append((raw, chain.id, ca, heavy, q))
    if not matches:
        raise ValueError("no experimental chain matches all residue IDs and sequence")
    matches.sort(key=lambda x: (x[0], x[1]))
    if matches[0][0] > 0.5:
        raise ValueError(f"experimental CA coordinates differ from locked native record: {matches[0][0]:.3f} A")
    if len(matches) > 1 and matches[1][0] <= 0.5:
        raise ValueError("ambiguous experimental chain mapping")
    selected = matches[0]
    q = selected[4]
    return selected[2], selected[3], q


def fetch_structure(destination):
    with urlopen(SOURCE_URL, timeout=120) as response:
        raw = response.read(MAX_COMPRESSED_BYTES + 1)
    if len(raw) > MAX_COMPRESSED_BYTES:
        raise ValueError("experimental source exceeds bounded compressed size")
    destination.write_bytes(gzip.decompress(raw))
    return hashlib.sha256(raw).hexdigest(), len(raw)


def run(root, output):
    root = Path(root)
    record = json.loads((root / "source_record.json").read_text())
    assert record["split"] == "train" and record["pdb_id"].lower() == "1nkw"
    paths = sorted((root / "swarm_0").glob("lightdock_*.pdb"))
    assert len(paths) == 30
    result = {"schema": 1, "train_example_id": record["example_id"], "source_url": SOURCE_URL,
              "model_scores_used": False, "original_validation_or_final_used": False,
              "generated_model_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}}
    try:
        source_path = Path("experimental_1nkw.cif")
        result["source_gz_sha256"], result["source_gz_bytes"] = fetch_structure(source_path)
        model = next(MMCIFParser(QUIET=True).get_structure("1nkw", str(source_path)).get_models())
        tc, th, tq = deposited_chain(model, record["target"])
        bc, bh, bq = deposited_chain(model, record["binder"])
        if tq["chain"] == bq["chain"]:
            raise ValueError("target and binder mapped to same chain")
        result["experimental_mapping"] = {"target": tq, "binder": bq}
        if any(q["backbone_complete_fraction"] < .95 or q["median_heavy_atoms_per_residue"] < 4
               for q in (tq, bq)):
            result.update(status="invalid_all_atom_deposition", candidate_count=len(paths),
                          qualified_count=0,
                          reason="deposited matched chains lack complete N/CA/C and heavy side-chain atoms")
            Path(output).write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
            print(result["status"], result["experimental_mapping"], flush=True)
            return
        import torch
        native_ca = cdist(tc, bc) <= 8
        receiver = np.flatnonzero(native_ca.any(axis=0))
        seed_digest = hashlib.sha256(json.dumps([49317, 0, record["example_id"]], sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        seed = int(seed_digest[:16], 16) % (2**63)
        permutation = torch.randperm(len(receiver), generator=torch.Generator().manual_seed(seed))
        masked = receiver[permutation[:max(1, math.ceil(len(receiver) * .15))].numpy()].tolist()
        tree = cKDTree(th)
        native_heavy_contacts = sum(map(len, tree.query_ball_point(bh, r=5)))
        result["native_heavy_contacts"] = native_heavy_contacts
        result["native_min_heavy_distance"] = float(tree.query(bh, k=1)[0].min())
        result["masked_binder_ca_indices"] = masked
        rows = []
        for path in paths:
            row = {"file": path.name, "sha256": result["generated_model_sha256"][path.name], "qualified": False}
            try:
                chains = parsed(path)
                pt = [c for c in chains if c[1] == record["target"]["sequence"]]
                pb = [c for c in chains if c[1] == record["binder"]["sequence"]]
                if len(pt) != 1 or len(pb) != 1:
                    raise ValueError("ambiguous docked chain sequence mapping")
                target_to_native_r, target_to_native_t, trms = align(pt[0][2], tc)
                source_to_docked_r, source_to_docked_t, brms = align(bc, pb[0][2])
                row.update(target_rigid_rmsd=trms, binder_rigid_rmsd=brms)
                if max(trms, brms) > .5:
                    raise ValueError("pose is not rigid transform of source monomers")
                moved_ca = (bc @ source_to_docked_r + source_to_docked_t) @ target_to_native_r + target_to_native_t
                moved_heavy = (bh @ source_to_docked_r + source_to_docked_t) @ target_to_native_r + target_to_native_t
                minimum = float(tree.query(moved_heavy, k=1)[0].min())
                contacts = sum(map(len, tree.query_ball_point(moved_heavy, r=5)))
                ratio = contacts / max(1, native_heavy_contacts)
                row.update(min_heavy_distance=minimum, heavy_contacts=contacts, heavy_contact_ratio=ratio)
                if minimum < 2.2:
                    raise ValueError("heavy clash")
                if not .7 <= ratio <= 1.3:
                    raise ValueError("heavy contact imbalance")
                metrics = eligible_ca(tc, bc, moved_ca, native_ca, masked)
                if metrics is None:
                    raise ValueError("CA receiver/degree/distance/pose gate")
                row.update(qualified=True, **metrics)
            except Exception as ex:
                row["reason"] = str(ex)[:180]
            rows.append(row)
        result.update(status="audited_experimental_atoms", candidate_count=len(rows),
                      qualified_count=sum(r["qualified"] for r in rows), rows=rows)
    except Exception as ex:
        result.update(status="experimental_source_unusable", error=str(ex)[:300], candidate_count=len(paths), qualified_count=0)
    Path(output).write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(result["status"], result.get("error", ""), result["qualified_count"], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root")
    p.add_argument("output")
    args = p.parse_args()
    run(args.root, args.output)
