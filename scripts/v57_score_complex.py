"""Run trained V57 on a structurally resolved target/binder record.

This scores masked native-residue reconstruction, NOT binding affinity.
Supply a manifest created by the existing locked preprocessing pipeline;
do not run on the original final holdout.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path

import torch
from interface_esm.data.dataset import read_manifest, record_to_pair
from interface_esm.data.interfaces import prepare_interface
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.v57_constrained import ConstrainedInterfaceHead


def run(args):
    import esm
    torch.set_num_threads(2)
    doc = read_manifest(args.manifest)
    rows = [r for r in doc["payload"]["records"] if r["example_id"] == args.example_id]
    if len(rows) != 1:
        raise ValueError("Expected exactly one matching example ID")
    row = rows[0]
    if row["split"] == "test":
        raise ValueError("Test split prohibited in this development scorer")
    pair = record_to_pair(row)
    if not bool(pair.target.atom_mask.all()) or not bool(pair.binder.atom_mask.all()):
        raise ValueError("This model requires complete N/CA/C atoms for both chains")
    backbone, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    backbone.eval()
    ex = prepare_interface(pair, alphabet)
    graph = build_oriented_interface_graph(pair.target.backbone, pair.binder.backbone)
    if not torch.equal(graph.edge_index, ex.graph.edge_index):
        raise ValueError("Oriented geometry does not match sequence graph")
    contacts = ex.mask.nonzero().flatten()
    if len(contacts) == 0:
        raise ValueError("No interface positions to score")
    if args.position is not None:
        chosen = torch.tensor([args.position - 1])
        if args.position < 1 or args.position > graph.n_binder:
            raise ValueError("1-based binder position out of range")
        if not ex.mask[chosen].all():
            raise ValueError("Requested residue is not in the 8 Angstrom contact set")
    else:
        chosen = contacts[:args.max_positions]
    token_ids = ex.binder_tokens.clone()
    token_ids[0, chosen + 1] = alphabet.mask_idx
    with torch.inference_mode():
        bind = backbone(token_ids, repr_layers=[3], return_contacts=False)
        targ = backbone(ex.target_tokens, repr_layers=[3], return_contacts=False)
    checkpoint = torch.load(args.checkpoint, map_location="cpu", weights_only=False)
    metadata = checkpoint["metadata"]
    if metadata["esm_checkpoint"] != "esm2_t6_8M_UR50D":
        raise ValueError("Checkpoint ESM identifier mismatch")
    dim = int(bind["representations"][3].shape[-1])
    vocab = int(bind["logits"].shape[-1])
    head = ConstrainedInterfaceHead(dim, vocab, attention=metadata["attention"],
                                    max_logit_shift=metadata["cap"])
    head.load_state_dict(checkpoint["model"], strict=True)
    head.eval()
    with torch.inference_mode():
        base = bind["logits"][0, 1:-1]
        out = head(bind["representations"][3][0, 1:-1],
                   targ["representations"][3][0, 1:-1], base, graph)
        base_probs = base.softmax(-1)
        fused_probs = out["fused"].softmax(-1)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    tokens = [alphabet.get_idx(a) for a in aa]
    positions = []
    for idx in chosen.tolist():
        top = sorted(((a, float(fused_probs[idx, t])) for a, t in zip(aa, tokens)),
                     key=lambda x: x[1], reverse=True)[:5]
        native_aa = pair.binder.sequence[idx]
        native_token = alphabet.get_idx(native_aa)
        positions.append({
            "binder_position_1based": idx + 1,
            "native_residue": native_aa,
            "native_esm_probability": float(base_probs[idx, native_token]),
            "native_fused_probability": float(fused_probs[idx, native_token]),
            "max_abs_logit_change": float(out["correction"][idx].abs().max()),
            "top5_reconstruction_candidates": [
                {"amino_acid": a, "vocab_probability": prob} for a, prob in top],
        })
    result = {
        "status": "TRAINED_MODEL_INFERENCE_SMOKE_NO_AFFINITY_OR_DESIGN_VALIDATION",
        "example_id": args.example_id, "source_split": row["split"],
        "model_seed": metadata["seed"], "attention": metadata["attention"],
        "train_manifest_sha256": metadata["manifest_sha256"],
        "original_test_or_holdout_scored": False, "positions": positions,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"example_id": args.example_id, "positions": len(positions),
                      "model_seed": metadata["seed"], "out": str(args.out)}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--example-id", required=True)
    p.add_argument("--checkpoint", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--position", type=int)
    p.add_argument("--max-positions", type=int, default=5)
    run(p.parse_args())

