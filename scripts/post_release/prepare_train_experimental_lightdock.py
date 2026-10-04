"""Build a fixed all-atom docking pilot from a full-index-unblocked Train pair.

Only pinned source coordinates and score-blind family/atom screens select the
pair and site restraints. No model scores or holdout residue labels enter.
"""
import hashlib
import json
from pathlib import Path

from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import FastMMCIFParser
import numpy as np
from scipy.spatial import cKDTree

from audit_train_lightdock import parsed
from screen_train_experimental_atoms import bounded, MAX_GZ, MAX_CIF, monomer


def selected_residues(model, sequence, ca, mapping):
    chain = model[mapping["chain"]]
    observed = [r for r in chain if r.id[0] == " " and r.resname in protein_letters_3to1 and "CA" in r]
    start = mapping["observed_start"]
    residues = observed[start:start + len(sequence)]
    assert len(residues) == len(sequence)
    assert "".join(protein_letters_3to1[r.resname] for r in residues) == sequence
    xyz = np.asarray([r["CA"].coord for r in residues], dtype=float)
    raw_rmsd = float(np.sqrt(np.mean(np.sum((xyz - ca) ** 2, axis=1))))
    assert raw_rmsd <= .5 and abs(raw_rmsd - mapping["raw_ca_rmsd"]) < .005
    assert sum(all(k in r for k in ("N", "CA", "C")) for r in residues) / len(residues) >= .95
    return residues


def write_chain(residues, chain_id, path):
    lines = []
    serial = 1
    for i, residue in enumerate(residues, 1):
        if i > 9999:
            raise ValueError("PDB residue numbering exceeds four digits")
        for atom in residue:
            selected = atom.selected_child if atom.is_disordered() else atom
            if serial > 99999:
                raise ValueError("PDB atom serial exceeds five digits")
            x, y, z = map(float, selected.coord)
            occ = selected.occupancy if selected.occupancy is not None else 1.0
            bf = selected.bfactor if selected.bfactor is not None else 0.0
            lines.append(f"ATOM  {serial:5d} {selected.fullname:4s} {residue.resname:>3s} {chain_id}{i:4d}    "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bf:6.2f}          {selected.element:>2s}\n")
            serial += 1
    lines.append("TER\nEND\n")
    Path(path).write_text("".join(lines))
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def record_chain(residues, sequence):
    xyz = np.zeros((len(residues), 3, 3), dtype=float)
    valid = np.zeros((len(residues), 3), dtype=bool)
    for i, r in enumerate(residues):
        xyz[i, 1] = r["CA"].coord
        valid[i, 1] = True
    return {"sequence": sequence, "sequence_scope": "observed_polymer",
            "residue_ids": [[i, ""] for i in range(1, len(residues) + 1)],
            "backbone": xyz.tolist(), "atom_mask": valid.tolist()}


def run(screen_path, atom_path, component_path, out_dir, selected_id=None):
    screen = json.loads(Path(screen_path).read_text())
    atom = json.loads(Path(atom_path).read_text())
    components = json.loads(Path(component_path).read_text())
    assert screen["sha256"] == components["sequence_screen_sha256"]
    assert atom["sha256"] == components["atom_screen_sha256"]
    survivors = set(components["surviving_atom_viable_ids"])
    if not survivors:
        raise ValueError("no full-index-unblocked atom-viable candidate")
    if selected_id is not None and selected_id not in survivors:
        raise ValueError("requested pair is not full-index-unblocked and atom-viable")
    chosen = next(e for e in screen["representatives"]
                  if e["official_row"]["id"] == selected_id) if selected_id else next(
                      e for e in screen["representatives"] if e["official_row"]["id"] in survivors)
    official = chosen["official_row"]
    evidence = next(r for r in atom["rows"] if r["id"] == official["id"])
    assert evidence["status"] == "viable_experimental_atoms"
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=False)
    R = monomer(official["holo_R_pdb"], chosen["source_sha256"][0])
    L = monomer(official["holo_L_pdb"], chosen["source_sha256"][1])
    assert [R[0], L[0]] == chosen["sequences"]
    from io import BytesIO
    import gzip
    raw_gz = bounded(evidence["deposition_url"], MAX_GZ)
    assert hashlib.sha256(raw_gz).hexdigest() == evidence["deposition_gz_sha256"]
    with gzip.GzipFile(fileobj=BytesIO(raw_gz)) as z:
        raw = z.read(MAX_CIF + 1)
    assert len(raw) <= MAX_CIF and hashlib.sha256(raw).hexdigest() == evidence["deposition_cif_sha256"]
    path = out / "deposition.cif"
    path.write_bytes(raw)
    model = next(FastMMCIFParser(QUIET=True).get_structure(official["pdb_id"], str(path)).get_models())
    rr = selected_residues(model, R[0], R[1], evidence["mapping"]["R"])
    lr = selected_residues(model, L[0], L[1], evidence["mapping"]["L"])
    roles = [("R", rr, R[0]), ("L", lr, L[0])]
    roles.sort(key=lambda x: (-len(x[2]), x[0]))
    target, binder = roles
    target_sha = write_chain(target[1], "R", out / "target.pdb")
    binder_sha = write_chain(binder[1], "L", out / "binder.pdb")
    pt = parsed(out / "target.pdb")
    pb = parsed(out / "binder.pdb")
    if len(pt) != 1 or len(pb) != 1 or pt[0][1] != target[2] or pb[0][1] != binder[2]:
        raise ValueError("written full-atom monomer sequence changed")
    if any(q[4]["backbone_complete_fraction"] < .95 or q[4]["median_heavy_atoms_per_residue"] < 4
           for q in (pt[0], pb[0])):
        raise ValueError("written PDB lost experimental atoms")
    native_tree = cKDTree(pt[0][3])
    native_heavy_contacts = sum(map(len, native_tree.query_ball_point(pb[0][3], r=5)))
    if abs(native_heavy_contacts - evidence["native_heavy_contacts_5a"]) > max(2, .005 * evidence["native_heavy_contacts_5a"]):
        raise ValueError("written PDB changed native heavy-atom contact count")
    tca = np.asarray([r["CA"].coord for r in target[1]])
    bca = np.asarray([r["CA"].coord for r in binder[1]])
    contact = np.linalg.norm(tca[:, None] - bca[None, :], axis=-1) <= 8
    if min(int(contact.any(axis=0).sum()), int(contact.any(axis=1).sum())) < 5:
        raise ValueError("source interface changed")
    tidx = sorted(np.flatnonzero(contact.any(axis=1)), key=lambda i: (-int(contact[i].sum()), i))[:3]
    bidx = sorted(np.flatnonzero(contact.any(axis=0)), key=lambda i: (-int(contact[:, i].sum()), i))[:3]
    restraints = [f"R R.{target[1][i].resname}.{i+1}" for i in tidx]
    restraints += [f"L L.{binder[1][i].resname}.{i+1}" for i in bidx]
    (out / "restraints.list").write_text("\n".join(restraints) + "\n")
    record = {"example_id": official["id"], "pdb_id": official["pdb_id"], "split": "train",
              "target": record_chain(target[1], target[2]),
              "binder": record_chain(binder[1], binder[2])}
    (out / "source_record.json").write_text(json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n")
    selection = ("explicit fixed full400 unblocked atom-viable Train ID" if selected_id else
                 "first in fixed sequence-screen rank among full-index-unblocked atom-viable Train representatives")
    metadata = {"schema": 1, "example_id": official["id"], "selection": selection,
                "component_audit_sha256": components["sha256"], "atom_screen_sha256": atom["sha256"],
                "deposition_url": evidence["deposition_url"],
                "deposition_gz_sha256": evidence["deposition_gz_sha256"],
                "deposition_cif_sha256": evidence["deposition_cif_sha256"],
                "source_chain_mapping": evidence["mapping"],
                "target_pdb_sha256": target_sha, "binder_pdb_sha256": binder_sha,
                "native_ca_edges": int(contact.sum()), "native_heavy_contacts_5a": native_heavy_contacts,
                "restraints": restraints,
                "seed": 49317, "swarm_count": 10, "glowworms_per_swarm": 30, "steps": 20,
                "model_scores_used": False, "original_validation_or_final_used": False}
    (out / "metadata.json").write_text(json.dumps(metadata, sort_keys=True, indent=2) + "\n")
    print(official["id"], target_sha, binder_sha, restraints, flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    for name in ("screen", "atom", "components", "output"):
        p.add_argument(name)
    p.add_argument("--id")
    a = p.parse_args()
    run(a.screen, a.atom, a.components, a.output, a.id)
