"""Score-blind observed-sequence and component screen for unused PINDER Train.

This bounded pilot examines the fixed first 120 rows of the archived SHA256 rank.
It does not claim independence from any unseen structural/remote homolog.
"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import PDBParser
import numpy as np

from interface_esm.data.cohort import row_keys
from interface_esm.data.dataset import canonical_json, digest

AA = set("ACDEFGHIKLMNPQRSTVWY")
URL = "https://pinderdata.org/2024-02/pdbs/"
N = 120


def fetch_one(name):
    with urlopen(URL + name, timeout=60) as response:
        raw = response.read(1_000_001)
    if len(raw) > 1_000_000:
        raise ValueError("PINDER monomer exceeds 1 MB")
    return raw


def chain_sequence(raw, path):
    path.write_bytes(raw)
    chains = list(next(PDBParser(QUIET=True).get_structure(path.stem, str(path)).get_models()))
    if len(chains) != 1:
        raise ValueError("expected one monomer chain")
    residues = [r for r in chains[0] if r.id[0] == " "]
    if any(r.resname not in protein_letters_3to1 or "CA" not in r for r in residues):
        raise ValueError("noncanonical or missing CA")
    seq = "".join(protein_letters_3to1[r.resname] for r in residues)
    ca = np.asarray([r["CA"].coord for r in residues], dtype=float)
    return seq, ca


def homolog(a, b, aligner):
    if a == b:
        return True
    if min(len(a), len(b)) / max(len(a), len(b)) < .4:
        return False
    alignment = next(iter(aligner.align(a, b)), None)
    if alignment is None:
        return False
    aligned = matches = 0
    for (a0, a1), (b0, b1) in zip(*alignment.aligned):
        aligned += a1 - a0
        matches += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    return bool(aligned and ((aligned / len(a) >= .8 and aligned / len(b) >= .8 and matches / aligned >= .3)
                              or (aligned >= 40 and aligned / min(len(a), len(b)) >= .8
                                  and aligned / max(len(a), len(b)) >= .4 and matches / aligned >= .4)))


def run(inventory_path, history_path, future_path, output, limit=N):
    inventory = json.loads(Path(inventory_path).read_text())
    history = json.loads(Path(history_path).read_text())
    future = json.loads(Path(future_path).read_text())
    old_sha = "9e65acc102372e132156d76757af3178a129ebc3f393fe890a39d8eb70862968"
    broad_sha = "a6eb9cc96da488e002eb3497df20be62d43399370da78017843463516632e760"
    if inventory["sha256"] == broad_sha:
        assert inventory["old_inventory_sha256"] == old_sha
        assert inventory["full400_alias_sha256"] == "fe212a9d4d7e1cbde8409a475db3189de692a33e192288b66b2767628acab2bb"
        assert len(inventory["candidate_rows"]) == 145
    else:
        assert inventory["sha256"] == old_sha
    assert history["sha256"] == inventory["historical_sha256"]
    assert future["sha256"] == inventory["future_manifest_sha256"]
    if limit not in (120, 400):
        raise ValueError("only frozen first-120 pilot or full-400 rank is allowed")
    selected = inventory["candidate_rows"][:limit]
    cache = Path("train_sequence_sources")
    cache.mkdir(exist_ok=True)
    names = sorted({r[k] for r in selected for k in ("holo_R_pdb", "holo_L_pdb")})
    errors = {}
    sources = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        futures = {name: pool.submit(fetch_one, name) for name in names}
        for i, name in enumerate(names):
            try:
                raw = futures[name].result()
                seq, ca = chain_sequence(raw, cache / name)
                sources[name] = (seq, ca, hashlib.sha256(raw).hexdigest())
            except Exception as ex:
                errors[name] = str(ex)[:180]
            if i % 40 == 0:
                print("source", i, "/", len(names), flush=True)
    reasons = Counter()
    eligible = []
    for row in selected:
        if any(row[k] in errors for k in ("holo_R_pdb", "holo_L_pdb")):
            reasons["monomer_download_or_parse"] += 1
            continue
        R, L = sources[row["holo_R_pdb"]], sources[row["holo_L_pdb"]]
        a, b = R[0], L[0]
        if set(a + b) - AA or not 30 <= len(a) <= 256 or not 30 <= len(b) <= 256 or len(a) + len(b) > 384:
            reasons["observed_sequence_length_or_noncanonical"] += 1
            continue
        contacts = np.linalg.norm(R[1][:, None] - L[1][None, :], axis=-1) <= 8
        if int(contacts.any(axis=0).sum()) < 5 or not contacts.any():
            reasons["no_ca_interface"] += 1
            continue
        eligible.append({"official_row": row, "sequences": [a, b],
                         "source_sha256": [R[2], L[2]], "ca_edges": int(contacts.sum())})
    old = sorted({s for r in history["records"] for s in r["sequences"]} |
                 {r[k]["sequence"] for r in future["payload"]["records"] for k in ("target", "binder")})
    novel = sorted({s for e in eligible for s in e["sequences"]} - set(old))
    allseq = old + novel
    lookup = {s: i for i, s in enumerate(allseq)}
    parent = list(range(len(allseq)))
    def find(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    aligner = PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                              open_gap_score=-10, extend_gap_score=-.5)
    comparisons = 0
    for n, a in enumerate(novel):
        i = lookup[a]
        for j, b in enumerate(allseq):
            if i == j or (j >= len(old) and j > i):
                continue
            if homolog(a, b, aligner):
                parent[find(i)] = find(j)
            comparisons += 1
        if n % 20 == 0:
            print("homology", n, "/", len(novel), flush=True)
    blocked = {find(i) for i in range(len(old))}
    survivors = []
    for e in eligible:
        groups = [find(lookup[s]) for s in e["sequences"]]
        if groups[0] == groups[1]:
            reasons["homologous_partners"] += 1
        elif set(groups) & blocked:
            reasons["historical_or_future_homology"] += 1
        else:
            e["family_groups"] = groups
            survivors.append(e)
    # Any shared sequence family or exact official key connects whole complexes.
    cparent = list(range(len(survivors)))
    def cfind(i):
        while i != cparent[i]:
            cparent[i] = cparent[cparent[i]]
            i = cparent[i]
        return i
    seen = {}
    for i, e in enumerate(survivors):
        for key in [("sequence", g) for g in e["family_groups"]] + list(row_keys(e["official_row"])):
            if key in seen:
                cparent[cfind(i)] = cfind(seen[key])
            else:
                seen[key] = i
    components = defaultdict(list)
    for i, e in enumerate(survivors):
        components[cfind(i)].append(e)
    reps = []
    for group in components.values():
        chosen = min(group, key=lambda e: digest(["unused-pinder-train-family-v1", e["official_row"]["id"]]))
        chosen["component_member_ids"] = sorted(e["official_row"]["id"] for e in group)
        reps.append(chosen)
    reps.sort(key=lambda e: digest(["unused-pinder-train-family-v1", e["official_row"]["id"]]))
    broad = inventory["sha256"] == broad_sha
    result = {"schema": 1, "score_blind": True, "source_inventory_sha256": inventory["sha256"],
              "historical_sha256": history["sha256"], "future_manifest_sha256": future["sha256"],
              "source_url_base": URL, "sampled_first": len(selected) if broad else limit,
              "source_count": len(sources),
              "source_errors": errors, "eligibility_rejections": dict(reasons),
              "observed_eligible": len(eligible), "homology_comparisons": comparisons,
              "unblocked_rows": len(survivors), "family_components": len(reps),
              "representatives": reps,
              "limitations": [(f"fixed first {len(selected)} of {len(inventory['candidate_rows'])} metadata candidates" if broad
                               else f"fixed first {limit} of 400 metadata candidates"), "remote/structural homology remains unexcluded",
                              "deposited all-atom chain mapping and interface not yet certified"]}
    if broad:
        result["sample_bound"] = limit
    result["sha256"] = digest(result)
    Path(output).write_text(canonical_json(result) + "\n")
    print("screened", len(eligible), len(survivors), len(reps), result["sha256"], flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    for field in ("inventory", "history", "future", "output"):
        p.add_argument(field)
    p.add_argument("--limit", type=int, default=N)
    args = p.parse_args()
    run(args.inventory, args.history, args.future, args.output, args.limit)
