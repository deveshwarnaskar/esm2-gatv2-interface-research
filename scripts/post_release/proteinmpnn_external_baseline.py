"""Descriptive, official CA-ProteinMPNN P0/P1 on locked post-release positions.

The 64 examples were already exposed to earlier diagnostics. This script never
fits or selects a model and must not be used for successor architecture choice.
Official conditional_probs conditions on all other binder residues, unlike the
15%-simultaneously-masked ESM/PST protocol; cross-family NLLs are not equated.
"""
import argparse
import gzip
import hashlib
import json
import random
import sys
from pathlib import Path

import numpy as np
import torch

MANIFEST_SHA = "6ea050c2526f925a793e0f11b9262b41ab5c8c2cba6bbfe455c848cb5640fe3b"
UPSTREAM_COMMIT = "8907e6671bfbfc92303b5f79c4b5e6ce47cdef57"
ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def load_locked(manifest, archived):
    doc = json.load(gzip.open(manifest, "rt"))
    if doc["sha256"] != MANIFEST_SHA or len(doc["payload"]["records"]) != 64:
        raise ValueError("independent manifest changed")
    if doc["payload"]["metadata"]["original_validation_or_final_scored"]:
        raise ValueError("original holdout was accessed")
    old = json.load(gzip.open(archived, "rt"))
    if old["independent_manifest_sha256"] != MANIFEST_SHA:
        raise ValueError("archived score/manifest mismatch")
    rows = {x["example_id"]: x for x in old["baseline"]["rows"]}
    if len(rows) != 64:
        raise ValueError("archived masks are incomplete")
    return doc["payload"]["records"], rows


def entry(record, complex_context):
    binder = record["binder"]
    chains = {"B": binder}
    if complex_context:
        chains["A"] = record["target"]
    d = {"name": record["example_id"] + ("_complex" if complex_context else "_binder"),
         "num_of_chains": len(chains), "seq": ""}
    for key in sorted(chains, reverse=True):  # official featurizer sorts B before fixed A
        x = chains[key]
        if len(x["sequence"]) != len(x["backbone"]) or not all(m[1] for m in x["atom_mask"]):
            raise ValueError("missing CA or sequence mapping")
        if any(a not in ALPHABET for a in x["sequence"]):
            raise ValueError("noncanonical amino acid")
        ca = [res[1] for res in x["backbone"]]
        d["seq_chain_" + key] = x["sequence"]
        d["coords_chain_" + key] = {"CA_chain_" + key: ca}
        d["seq"] += x["sequence"]
    return d


def score_one(model, record, positions, complex_context, device, utils):
    d = entry(record, complex_context)
    packed = utils.tied_featurize([d], device, {d["name"]: (["B"], ["A"] if complex_context else [])}, ca_only=True)
    X, S, atom_mask, lengths, chain_M, chain_encoding, _, _, _, _, chain_M_pos, _, residue_idx = packed[:13]
    binder = record["binder"]["sequence"]
    if len(positions) == 0 or max(positions) >= len(binder):
        raise ValueError("invalid design mask")
    expected = torch.tensor([ALPHABET.index(a) for a in binder], device=device)
    if not torch.equal(S[0, :len(binder)], expected):
        raise ValueError("official featurizer binder ordering changed")
    if int(chain_M[0].sum()) != len(binder) or not torch.all(atom_mask[0] > 0):
        raise ValueError("missing target/binder coordinates")
    chain_M.zero_()
    chain_M[0, positions] = 1
    torch.manual_seed(49317)
    randn = torch.randn_like(chain_M)
    with torch.no_grad():
        logp = model.conditional_probs(X, S, atom_mask, chain_M * chain_M_pos,
                                       residue_idx, chain_encoding, randn, backbone_only=False)
    selected = logp[0, positions, :20]
    selected = selected - torch.logsumexp(selected, dim=-1, keepdim=True)
    labels = expected[positions]
    nll = -selected[torch.arange(len(positions)), labels].cpu().numpy()
    return nll.tolist(), selected.cpu().numpy().tolist()


def bootstrap_delta(rows, repeats=10000):
    diffs = np.array([r["complex_nll"] - r["binder_nll"] for r in rows])
    rng = np.random.default_rng(49317)
    sims = diffs[rng.integers(len(diffs), size=(repeats, len(diffs)))].mean(axis=1)
    return {"mean": float(diffs.mean()), "ci95": [float(v) for v in np.quantile(sims, [.025, .975])]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("archived_scores")
    ap.add_argument("upstream")
    ap.add_argument("output")
    ap.add_argument("--limit", type=int, default=64)
    args = ap.parse_args()
    if not 1 <= args.limit <= 64:
        raise ValueError("bounded limit must be 1..64")
    records, fixed_rows = load_locked(args.manifest, args.archived_scores)
    torch.set_num_threads(2)
    torch.manual_seed(49317)
    random.seed(49317)
    np.random.seed(49317)
    sys.path.insert(0, str(Path(args.upstream).resolve()))
    import protein_mpnn_utils as utils
    checkpoint = Path(args.upstream) / "ca_model_weights" / "v_48_020.pt"
    c = torch.load(checkpoint, map_location="cpu", weights_only=False)
    model = utils.ProteinMPNN(ca_only=True, num_letters=21, node_features=128,
                              edge_features=128, hidden_dim=128, num_encoder_layers=3,
                              num_decoder_layers=3, augment_eps=0, k_neighbors=c["num_edges"])
    model.load_state_dict(c["model_state_dict"])
    model.eval()
    rows = []
    for record in records[:args.limit]:
        key = record["example_id"]
        old = fixed_rows[key]
        positions = old["positions"]
        if record["provenance"]["diagnostic_component"] != old["family"]:
            raise ValueError("family identity mismatch")
        binder_nll, binder_logp = score_one(model, record, positions, False, "cpu", utils)
        complex_nll, complex_logp = score_one(model, record, positions, True, "cpu", utils)
        rows.append({"example_id": key, "family": old["family"], "positions": positions,
                     "binder_nll": float(np.mean(binder_nll)),
                     "complex_nll": float(np.mean(complex_nll)),
                     "binder_position_nll": binder_nll, "complex_position_nll": complex_nll,
                     "binder_logp20": binder_logp, "complex_logp20": complex_logp})
        print(key, rows[-1]["binder_nll"], rows[-1]["complex_nll"], flush=True)
    report = {"schema": 1, "purpose": "descriptive conditional sequence design baseline; no new selection",
              "manifest_sha256": MANIFEST_SHA, "official_proteinmpnn_commit": UPSTREAM_COMMIT,
              "ca_checkpoint_sha256": hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
              "model_name": "CA-ProteinMPNN v_48_020", "requested": args.limit,
              "scored": len(rows), "mask_count": sum(len(r["positions"]) for r in rows),
              "original_holdout_scored": False,
              "context": "all other binder residues and fixed target sequence visible; target geometry in complex arm",
              "comparability_limit": "not the same 15%-simultaneous-mask context as ESM-2/PST; native residue NLL is not binding",
              "rows": rows, "paired_family_complex_minus_binder": bootstrap_delta(rows)}
    Path(args.output).write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(json.dumps({k: report[k] for k in ["scored", "mask_count", "paired_family_complex_minus_binder"]}))


if __name__ == "__main__":
    main()
