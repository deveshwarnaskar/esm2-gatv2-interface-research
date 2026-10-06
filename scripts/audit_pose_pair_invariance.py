"""Audit whether two PDB complexes differ predominantly in target-binder pose.

The caller must predeclare chain mapping, design residue IDs and eligibility
thresholds before model scoring. This diagnostic does not assign binding labels.
"""
import argparse
import json
from collections import OrderedDict
from pathlib import Path

import numpy as np

BACKBONE = ("N", "CA", "C", "O")


def load_pdb(path):
    chains = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        if line[16] not in (" ", "A"):
            continue
        atom = line[12:16].strip()
        if not atom or line[76:78].strip().upper() in {"H", "D"}:
            continue
        chain = line[21]
        key = (int(line[22:26]), line[26].strip())
        residue = chains.setdefault(chain, OrderedDict()).setdefault(
            key, {"name": line[17:20].strip(), "atoms": {}})
        if residue["name"] != line[17:20].strip():
            raise ValueError(f"inconsistent residue name at {chain}:{key}")
        if atom in residue["atoms"]:
            raise ValueError(f"duplicate atom {chain}:{key}:{atom}")
        residue["atoms"][atom] = np.array([float(line[30+i:34+i+4]) for i in (0, 8, 16)])
    if not chains:
        raise ValueError(f"no ATOM coordinates in {path}")
    return chains


def compare_chain(native, decoy, label):
    if list(native) != list(decoy):
        raise ValueError(f"{label} residue identifiers/order differ; map source chains first")
    if [(k, native[k]["name"]) for k in native] != [(k, decoy[k]["name"]) for k in decoy]:
        raise ValueError(f"{label} residue names differ; this is not pose-only")
    keys = list(native)
    for k in keys:
        if any(a not in native[k]["atoms"] or a not in decoy[k]["atoms"] for a in BACKBONE):
            raise ValueError(f"missing N/CA/C/O in {label}:{k}")
    x = np.array([decoy[k]["atoms"][a] for k in keys for a in BACKBONE])
    y = np.array([native[k]["atoms"][a] for k in keys for a in BACKBONE])
    return keys, x, y


def align(x, y):
    if len(x) != len(y) or len(x) < 3:
        raise ValueError("insufficient corresponding atoms")
    xc, yc = x.mean(axis=0), y.mean(axis=0)
    u, _, vt = np.linalg.svd((x - xc).T @ (y - yc))
    fix = np.eye(3)
    fix[-1, -1] = np.linalg.det(u @ vt)
    r = u @ fix @ vt
    t = yc - xc @ r
    rmsd = float(np.sqrt(np.mean(np.sum((x @ r + t - y) ** 2, axis=1))))
    return r, t, rmsd


def contacts(binder_residue, target, cutoff, transform=None):
    b = np.array(list(binder_residue["atoms"].values()))
    indices = []
    pairs = 0
    min_distance = float("inf")
    for k, res in target.items():
        t = np.array(list(res["atoms"].values()))
        if transform is not None:
            t = t @ transform[0] + transform[1]
        d = np.linalg.norm(b[:, None, :] - t[None, :, :], axis=2)
        near = int(np.count_nonzero(d <= cutoff))
        if near:
            indices.append(list(k))
        pairs += near
        min_distance = min(min_distance, float(np.min(d)))
    return indices, pairs, min_distance


def report(native_path, decoy_path, binder_chain, target_chain, design, ca_cutoff=8.,
           heavy_cutoff=5., clash_cutoff=2.):
    n, d = load_pdb(native_path), load_pdb(decoy_path)
    target_chains = [target_chain] if isinstance(target_chain, str) else list(target_chain)
    if not target_chains or len(target_chains) != len(set(target_chains)) or binder_chain in target_chains:
        raise ValueError("binder and target chain group must be disjoint and unique")
    if any(c not in a for a in (n, d) for c in [binder_chain, *target_chains]):
        raise ValueError("one or more requested chains are missing")
    bk, bx, by = compare_chain(n[binder_chain], d[binder_chain], "binder")
    mapped = [compare_chain(n[ch], d[ch], f"target {ch}") for ch in target_chains]
    tx, ty = np.concatenate([z[1] for z in mapped]), np.concatenate([z[2] for z in mapped])
    native_target = OrderedDict(((ch, *k), v) for ch in target_chains for k, v in n[ch].items())
    decoy_target = OrderedDict(((ch, *k), v) for ch in target_chains for k, v in d[ch].items())
    br, bt, binder_rmsd = align(bx, by)
    _, _, target_internal_rmsd = align(tx, ty)
    if not design or any(k not in n[binder_chain] for k in design) or len(design) != len(set(design)):
        raise ValueError("design residue identifiers missing or repeated")
    rows = []
    for k in design:
        native_b = n[binder_chain][k]
        nc = OrderedDict((j, {"atoms": {"CA": r["atoms"]["CA"]}}) for j, r in native_target.items())
        dc = OrderedDict((j, {"atoms": {"CA": r["atoms"]["CA"]}}) for j, r in decoy_target.items())
        bn_ca = {"atoms": {"CA": native_b["atoms"]["CA"]}}
        na, ne, _ = contacts(bn_ca, nc, ca_cutoff)
        da, de, _ = contacts(bn_ca, dc, ca_cutoff, (br, bt))
        nh, npe, nd = contacts(native_b, native_target, heavy_cutoff)
        dh, dpe, dd = contacts(native_b, decoy_target, heavy_cutoff, (br, bt))
        rows.append({"binder_residue": [k[0], k[1]], "native_ca_target_residues": na,
                     "decoy_ca_target_residues": da, "native_ca_edges": ne,
                     "decoy_ca_edges": de, "native_heavy_target_residues": nh,
                     "decoy_heavy_target_residues": dh, "native_heavy_atom_pairs": npe,
                     "decoy_heavy_atom_pairs": dpe, "native_nearest_heavy_angstrom": nd,
                     "decoy_nearest_heavy_angstrom": dd,
                     "retained_ca_contact": bool(na and da),
                     "retained_heavy_contact": bool(nh and dh)})
    def clash_count(binder, target, transform=None):
        b = np.array([a for res in binder.values() for a in res["atoms"].values()])
        t = np.array([a for res in target.values() for a in res["atoms"].values()])
        if transform is not None:
            t = t @ transform[0] + transform[1]
        # Chunks keep the pairwise array bounded for large antigens.
        return int(sum(np.count_nonzero(np.sum((b[i:i+256, None, :] - t[None, :, :])**2, axis=2)
                                        < clash_cutoff**2) for i in range(0, len(b), 256)))
    return {"schema_version": 1, "status": "GEOMETRY_DIAGNOSTIC_NOT_BINDING_LABEL",
            "native_path": str(native_path), "decoy_path": str(decoy_path),
            "binder_chain": binder_chain, "target_chains": target_chains,
            "binder_residue_count": len(bk), "target_residue_count": len(native_target),
            "binder_backbone_rmsd_angstrom": binder_rmsd,
            "target_internal_backbone_rmsd_angstrom": target_internal_rmsd,
            "target_displacement_after_binder_alignment_angstrom": float(np.mean(np.linalg.norm(
                tx @ br + bt - ty, axis=1))),
            "ca_contact_cutoff_angstrom": ca_cutoff, "heavy_contact_cutoff_angstrom": heavy_cutoff,
            "clash_cutoff_angstrom": clash_cutoff,
            "native_interchain_heavy_atom_pairs_below_clash_cutoff": clash_count(n[binder_chain], native_target),
            "decoy_interchain_heavy_atom_pairs_below_clash_cutoff": clash_count(n[binder_chain], decoy_target, (br, bt)),
            "n_design": len(rows),
            "retained_ca_contact_positions": sum(r["retained_ca_contact"] for r in rows),
            "retained_heavy_contact_positions": sum(r["retained_heavy_contact"] for r in rows),
            "per_design_position": rows,
            "limitation": "Exact PDB residue identifiers, names and complete backbone required. Caller must freeze eligibility thresholds and source pose-quality labels independently before scoring."}


def parse_position(raw):
    # e.g. 42, -1, 42A; insertion codes are part of the PDB auth residue ID.
    import re
    m = re.fullmatch(r"(-?\d+)([A-Za-z]?)", raw)
    if not m:
        raise argparse.ArgumentTypeError(f"bad PDB residue ID: {raw}")
    return int(m[1]), m[2]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("native", type=Path)
    p.add_argument("decoy", type=Path)
    p.add_argument("--binder-chain", required=True)
    p.add_argument("--target-chain", action="append", required=True,
                   help="Repeat for a multichain target, e.g. --target-chain A --target-chain B")
    p.add_argument("--design-residue", type=parse_position, action="append", required=True)
    p.add_argument("--ca-cutoff", type=float, default=8.)
    p.add_argument("--heavy-cutoff", type=float, default=5.)
    p.add_argument("--clash-cutoff", type=float, default=2.)
    a = p.parse_args()
    print(json.dumps(report(a.native, a.decoy, a.binder_chain, a.target_chain,
                            a.design_residue, a.ca_cutoff, a.heavy_cutoff, a.clash_cutoff), indent=2))
