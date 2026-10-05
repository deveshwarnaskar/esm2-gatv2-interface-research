"""Score-blind deposited-atom screen for fixed unused PINDER Train components.

Exact observed sequences and native Cα coordinates map PINDER monomers to the
deposited model, regardless of chain names and numbering. Uncertain mappings
are rejected; only complete experimental atom sources are reported viable.
"""
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import FastMMCIFParser, PDBParser
import numpy as np
from scipy.spatial import cKDTree


ROOT = "https://pinderdata.org/2024-02/pdbs/"
MAX_GZ = 64 * 1024 * 1024
MAX_CIF = 256 * 1024 * 1024


def bounded(url, limit):
    with urlopen(url, timeout=120) as response:
        raw = response.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"source exceeds {limit} byte cap")
    return raw


def monomer(name, expected):
    raw = bounded(ROOT + name, 1_000_000)
    sha = hashlib.sha256(raw).hexdigest()
    if sha != expected:
        raise ValueError("PINDER source SHA mismatch")
    path = Path("train_source_tmp.pdb")
    path.write_bytes(raw)
    chains = list(next(PDBParser(QUIET=True).get_structure(name, str(path)).get_models()))
    if len(chains) != 1:
        raise ValueError("ambiguous PINDER monomer")
    residues = [r for r in chains[0] if r.id[0] == " "]
    if any(r.resname not in protein_letters_3to1 or "CA" not in r for r in residues):
        raise ValueError("PINDER noncanonical/missing CA")
    seq = "".join(protein_letters_3to1[r.resname] for r in residues)
    ca = np.asarray([r["CA"].coord for r in residues], dtype=float)
    return seq, ca, sha


def map_chain(model, sequence, source_ca):
    choices = []
    for chain in model:
        residues = [r for r in chain if r.id[0] == " " and r.resname in protein_letters_3to1 and "CA" in r]
        observed = "".join(protein_letters_3to1[r.resname] for r in residues)
        start = 0
        while True:
            start = observed.find(sequence, start)
            if start < 0:
                break
            part = residues[start:start + len(sequence)]
            ca = np.asarray([r["CA"].coord for r in part], dtype=float)
            rmsd = float(np.sqrt(np.mean(np.sum((ca - source_ca) ** 2, axis=1))))
            if rmsd <= .5:
                heavy = np.asarray([a.coord for r in part for a in r if a.element.upper() not in {"H", "D"}], dtype=float)
                quality = {"chain": chain.id, "observed_start": start, "residues": len(part),
                           "raw_ca_rmsd": rmsd, "heavy_atoms": len(heavy),
                           "backbone_complete_fraction": sum(all(x in r for x in ("N", "CA", "C")) for r in part) / len(part),
                           "median_heavy_atoms_per_residue": float(np.median([sum(a.element.upper() not in {"H", "D"} for a in r) for r in part]))}
                choices.append((quality, heavy))
            start += 1
    if len(choices) != 1:
        raise ValueError(f"expected unique exact-sequence/Cα coordinate chain, found {len(choices)}")
    return choices[0]


def run(screen_path, output):
    screen = json.loads(Path(screen_path).read_text())
    body = json.dumps({k: v for k, v in screen.items() if k != "sha256"},
                      sort_keys=True, separators=(",", ":"), allow_nan=False)
    assert hashlib.sha256(body.encode()).hexdigest() == screen["sha256"]
    old_sha = "9e65acc102372e132156d76757af3178a129ebc3f393fe890a39d8eb70862968"
    broad_sha = "a6eb9cc96da488e002eb3497df20be62d43399370da78017843463516632e760"
    if screen["source_inventory_sha256"] == broad_sha:
        assert screen["sampled_first"] == 145 and screen["sample_bound"] == 400
    else:
        assert screen["source_inventory_sha256"] == old_sha
        assert screen["sampled_first"] in (120, 400)
    rows = []
    for index, e in enumerate(screen["representatives"]):
        official = e["official_row"]
        id_ = official["pdb_id"].lower()
        row = {"id": official["id"], "pdb_id": id_, "status": "rejected",
               "pinder_source_sha256": e["source_sha256"],
               "component_member_ids": e["component_member_ids"]}
        try:
            R = monomer(official["holo_R_pdb"], e["source_sha256"][0])
            L = monomer(official["holo_L_pdb"], e["source_sha256"][1])
            if [R[0], L[0]] != e["sequences"]:
                raise ValueError("source sequence changed")
            url = f"https://files.rcsb.org/download/{id_}.cif.gz"
            compressed = bounded(url, MAX_GZ)
            row["deposition_url"] = url
            row["deposition_gz_sha256"] = hashlib.sha256(compressed).hexdigest()
            cif_path = Path("train_deposition_tmp.cif")
            with gzip.GzipFile(fileobj=__import__("io").BytesIO(compressed)) as stream:
                data = stream.read(MAX_CIF + 1)
            if len(data) > MAX_CIF:
                raise ValueError("deposited CIF exceeds decompressed bound")
            cif_path.write_bytes(data)
            row["deposition_cif_sha256"] = hashlib.sha256(data).hexdigest()
            model = next(FastMMCIFParser(QUIET=True).get_structure(id_, str(cif_path)).get_models())
            (rq, rh), (lq, lh) = map_chain(model, R[0], R[1]), map_chain(model, L[0], L[1])
            if rq["chain"] == lq["chain"]:
                raise ValueError("both monomers map to same deposited chain")
            row["mapping"] = {"R": rq, "L": lq}
            if any(q["backbone_complete_fraction"] < .95 or q["median_heavy_atoms_per_residue"] < 4
                   for q in (rq, lq)):
                raise ValueError("deposited chains lack complete all-atom coordinates")
            contacts = np.linalg.norm(R[1][:, None] - L[1][None, :], axis=-1) <= 8
            if min(int(contacts.any(axis=0).sum()), int(contacts.any(axis=1).sum())) < 5:
                raise ValueError("insufficient source Cα interface")
            tree = cKDTree(rh)
            row["native_min_heavy_distance"] = float(tree.query(lh, k=1)[0].min())
            row["native_heavy_contacts_5a"] = sum(map(len, tree.query_ball_point(lh, r=5)))
            row["native_ca_edges_8a"] = int(contacts.sum())
            if row["native_heavy_contacts_5a"] <= 0:
                raise ValueError("no native all-atom interface contacts")
            row["status"] = "viable_experimental_atoms"
        except Exception as ex:
            row["reason"] = str(ex)[:200]
        rows.append(row)
        print("atom screen", index + 1, "/", len(screen["representatives"]), row["status"], flush=True)
    result = {"schema": 1, "score_blind": True, "sequence_screen_sha256": screen["sha256"],
              "candidate_components": len(rows), "status_counts": dict(Counter(r["status"] for r in rows)),
              "rows": rows,
              "limitations": ["exact observed sequence and raw CA mapping only; partial/domain mappings rejected",
                              "sequence family representatives provisional; remote/structural homology unresolved",
                              "no docking poses or model scores used"]}
    body = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False)
    result["sha256"] = hashlib.sha256(body.encode()).hexdigest()
    Path(output).write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(result["status_counts"], result["sha256"], flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("screen")
    p.add_argument("output")
    args = p.parse_args()
    run(args.screen, args.output)
