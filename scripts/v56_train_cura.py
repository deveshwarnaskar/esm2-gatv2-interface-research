"""One-day CURA-IF source-only development pilot (PINDER TRAIN/VAL ONLY).

Frozen ESM-2 8M computes masked binder sequence states; a trainable GATv2
branch learns counterfactual registration utility. No test or sealed holdout.
The 6/5-complex pilot cannot establish a publication-quality improvement.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import random
import time
from pathlib import Path
import torch
from torch.nn import functional as F
from interface_esm.data.dataset import ComplexDataset, read_manifest
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.cura_interface import CURAInterface, loss_terms, counterfactual_registration


def build_cache(root, out, manifest, expected_train, expected_val):
    import esm
    torch.set_num_threads(2)
    backbone, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    backbone.eval()
    for p in backbone.parameters():
        p.requires_grad_(False)
    doc = read_manifest(manifest)
    counts = {s: sum(r["split"] == s for r in doc["payload"]["records"])
              for s in ("train", "val")}
    if counts != {"train": expected_train, "val": expected_val}:
        raise ValueError("Pilot split mismatch: " + str(counts))
    cached = {"train": [], "val": [], "manifest_sha256": doc["sha256"],
              "esm_checkpoint": "esm2_t6_8M_UR50D", "mask_seed": 2026,
              "mask_epoch": 0, "mask_fraction": 0.15}
    with torch.inference_mode():
        for split in ("train", "val"):
            ds = ComplexDataset(manifest, split, alphabet,
                                mask_fraction=0.15, mask_seed=2026, geometry="ca")
            for idx in range(len(ds)):
                s = ds[idx]
                x = s.example
                pair = ds.pairs[idx]
                if not pair.target.atom_mask.all() or not pair.binder.atom_mask.all():
                    raise ValueError("Missing N/CA/C backbone atoms")
                g = build_oriented_interface_graph(pair.target.backbone, pair.binder.backbone)
                if not torch.equal(g.edge_index, x.graph.edge_index):
                    raise ValueError("Graph mismatch to original V54 contacts")
                b = backbone(x.binder_tokens, repr_layers=[3], return_contacts=False)
                t = backbone(x.target_tokens, repr_layers=[3], return_contacts=False)
                cached[split].append({
                    "example_id": s.example_id, "family": s.family,
                    "binder_h": b["representations"][3][0, 1:-1].detach().clone(),
                    "target_h": t["representations"][3][0, 1:-1].detach().clone(),
                    "base_logits": b["logits"][0, 1:-1].detach().clone(),
                    "labels": x.labels[0, 1:-1].detach().clone(),
                    "mask": x.mask.detach().clone(),
                    "edge_index": g.edge_index.detach().clone(),
                    "edge_features": g.edge_features.detach().clone(),
                    "n_target": g.n_target, "n_binder": g.n_binder,
                })
                print(json.dumps({"stage": "cache", "split": split, "index": idx + 1,
                                  "count": len(ds), "id": s.example_id}), flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    torch.save(cached, out)
    print(json.dumps({"stage": "cache_complete", "path": str(out),
                      "counts": counts, "sha": doc["sha256"]}), flush=True)


def unpack(item):
    from interface_esm.graph import InterfaceGraph
    graph = InterfaceGraph(item["edge_index"], item["edge_features"],
                           item["n_target"], item["n_binder"])
    graph.validate()
    return graph


def ce_metric(logits, labels, mask):
    idx = mask.nonzero().flatten()
    return float(F.cross_entropy(logits[idx], labels[idx]).detach())


def accuracy(logits, labels, mask):
    idx = mask.nonzero().flatten()
    return float((logits[idx].argmax(-1) == labels[idx]).float().mean())


def evaluate(model, samples):
    model.eval()
    rows = []
    with torch.no_grad():
        for item in samples:
            g = unpack(item)
            output = model(item["binder_h"], item["target_h"], item["base_logits"], g,
                           shift=max(1, g.n_target // 3))
            base = item["base_logits"]
            labels, mask = item["labels"], item["mask"]
            rows.append({
                "id": item["example_id"], "family": item["family"],
                "masked_positions": int(mask.sum()),
                "esm_nll": ce_metric(base, labels, mask),
                "cura_nll": ce_metric(output["fused"], labels, mask),
                "always_on_nll": ce_metric(output["always_on"], labels, mask),
                "counterfactual_nll": ce_metric(output["counterfactual"], labels, mask),
                "esm_top1": accuracy(base, labels, mask),
                "cura_top1": accuracy(output["fused"], labels, mask),
                "always_on_top1": accuracy(output["always_on"], labels, mask),
                "mean_utility": float(output["utility"][mask].mean()),
                "representation_separation": float(
                    (output["native_residual"] - output["counterfactual_residual"])
                    .square().mean().sqrt()),
            })
    return rows


def run(args):
    start = time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    cache = torch.load(args.cache, map_location="cpu", weights_only=False)
    doc = read_manifest(args.manifest)
    if cache["manifest_sha256"] != doc["sha256"] or len(cache["train"]) != args.expected_train or len(cache["val"]) != args.expected_val:
        raise ValueError("Cached frozen ESM features don't match locked split")
    dim = int(cache["train"][0]["binder_h"].shape[-1])
    vocab = int(cache["train"][0]["base_logits"].shape[-1])
    model = CURAInterface(dim, vocab, attention=args.attention)
    params = list(model.parameters())
    optimizer = torch.optim.AdamW(params, lr=args.lr, weight_decay=0.01)
    history = []
    for epoch in range(args.epochs):
        model.train()
        order = torch.randperm(len(cache["train"]),
                               generator=torch.Generator().manual_seed(args.seed + epoch)).tolist()
        epoch_losses = []
        for i in order:
            item = cache["train"][i]
            graph = unpack(item)
            optimizer.zero_grad(set_to_none=True)
            output = model(item["binder_h"], item["target_h"], item["base_logits"],
                           graph, shift=max(1, graph.n_target // 3))
            loss, terms = loss_terms(output, item["base_logits"], item["labels"], item["mask"])
            if not torch.isfinite(loss):
                raise FloatingPointError("Non-finite CURA loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 1.0, error_if_nonfinite=True)
            optimizer.step()
            epoch_losses.append(float(loss.detach()))
        rows = evaluate(model, cache["val"])
        entry = {"epoch": epoch + 1, "train_loss": sum(epoch_losses) / len(epoch_losses),
                 "validation_cura_nll": sum(r["cura_nll"] for r in rows) / len(rows)}
        history.append(entry)
        print(json.dumps({"stage": "epoch", "seed": args.seed,
                          "attention": args.attention, **entry}), flush=True)
    rows = evaluate(model, cache["val"])
    keys = ["esm_nll", "cura_nll", "always_on_nll", "counterfactual_nll",
            "esm_top1", "cura_top1", "always_on_top1", "mean_utility"]
    means = {key: sum(r[key] for r in rows) / len(rows) for key in keys}
    result = {
        "status": "TRAINED_DEVELOPMENT_ONLY_NOT_INDEPENDENT_VALIDATION",
        "architecture": "ESM2-layer3-frozen + GATv2 counterfactual utility router (post-logit prototype)",
        "attention": args.attention, "seed": args.seed, "epochs": args.epochs,
        "learning_rate": args.lr, "train_examples": len(cache["train"]), "validation_examples": len(cache["val"]),
        "split_manifest_sha256": doc["sha256"], "trainable_parameters": sum(p.numel() for p in params),
        "esm_checkpoint": cache["esm_checkpoint"], "no_test_or_sealed_holdout": True,
        "mask_fraction": cache["mask_fraction"], "counterfactual": "shifted target registration, same edge features",
        "weights": {"counterfactual": 0.25, "utility": 0.25, "guard": 0.1},
        "selection": "final epoch predeclared, no validation best-epoch selection",
        "means": means, "rows": rows, "history": history,
        "elapsed_seconds": time.monotonic() - start,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    torch.save({"model": model.state_dict(), "metadata": {k: result[k] for k in
                ("architecture", "attention", "seed", "epochs", "split_manifest_sha256")}},
               args.out.with_suffix(".pt"))
    print(json.dumps({"stage": "FINAL", "seed": args.seed,
                      "attention": args.attention, "means": means,
                      "elapsed_seconds": result["elapsed_seconds"]}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--cache", type=Path, default=Path("results/v56_frozen_esm_cache.pt"))
    parser.add_argument("--out", type=Path, default=Path("results/v56_cura_seed7.json"))
    parser.add_argument("--cache-only", action="store_true")
    parser.add_argument("--manifest", type=Path, default=Path("results/pilot_manifest.json"))
    parser.add_argument("--expected-train", type=int, default=6)
    parser.add_argument("--expected-val", type=int, default=5)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--epochs", type=int, default=3)
    parser.add_argument("--lr", type=float, default=0.001)
    parser.add_argument("--attention", choices=["gatv2", "mean"], default="gatv2")
    args = parser.parse_args()
    if args.cache_only:
        build_cache(args.root, args.cache, args.manifest, args.expected_train, args.expected_val)
    else:
        run(args)




