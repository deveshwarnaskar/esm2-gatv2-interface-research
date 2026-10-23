"""V57 frozen-ESM-2 cached features + bounded trainable GATv2/mean head.

Data: same source-only historical 222-train/62-dev split as V56.
Does NOT open the original PINDER test, final holdout, or measured assays.
"""
from __future__ import annotations
import argparse
import json
import random
import time
from pathlib import Path

import torch
from torch.nn import functional as F
from interface_esm.graph import InterfaceGraph
from interface_esm.v57_constrained import ConstrainedInterfaceHead, constrained_loss


def graph_of(item):
    graph = InterfaceGraph(item["edge_index"], item["edge_features"],
                           item["n_target"], item["n_binder"])
    graph.validate()
    return graph


def sample_metrics(logits, labels, mask):
    selected = mask.nonzero().flatten()
    return (float(F.cross_entropy(logits[selected], labels[selected])),
            float((logits[selected].argmax(-1) == labels[selected]).float().mean()))


def evaluate(model, examples):
    model.eval()
    rows = []
    with torch.no_grad():
        for item in examples:
            graph = graph_of(item)
            out = model(item["binder_h"], item["target_h"], item["base_logits"], graph)
            base_nll, base_top1 = sample_metrics(item["base_logits"], item["labels"], item["mask"])
            fused_nll, fused_top1 = sample_metrics(out["fused"], item["labels"], item["mask"])
            # This changes the sequence features assigned to the same physical coordinates.
            # It is a cheap diagnostic, NOT a geometry-consistent wrong-pose control.
            scrambled_target = item["target_h"].roll(max(1, graph.n_target // 3), dims=0)
            scrambled = model(item["binder_h"], scrambled_target, item["base_logits"], graph)
            shuffled_nll, _ = sample_metrics(scrambled["fused"], item["labels"], item["mask"])
            rows.append({
                "id": item["example_id"], "family": item["family"],
                "masked_positions": int(item["mask"].sum()),
                "esm_nll": base_nll, "fused_nll": fused_nll,
                "shuffled_target_nll": shuffled_nll,
                "esm_top1": base_top1, "fused_top1": fused_top1,
                "mean_utility": float(out["utility"][item["mask"]].mean()),
                "mean_abs_shift": float(out["correction"][item["mask"]].abs().mean()),
                "max_abs_shift": float(out["correction"].abs().max()),
            })
    return rows


def run(args):
    start = time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    cache = torch.load(args.cache, map_location="cpu", weights_only=False)
    if len(cache.get("train", [])) != args.expected_train or len(cache.get("val", [])) != args.expected_val:
        raise ValueError("Cache split counts do not match the predeclared source-only protocol")
    if args.manifest_sha256 and cache["manifest_sha256"] != args.manifest_sha256:
        raise ValueError("Manifest digest mismatch")
    examples = cache["train"]
    dim = int(examples[0]["binder_h"].shape[-1])
    vocab = int(examples[0]["base_logits"].shape[-1])
    model = ConstrainedInterfaceHead(dim, vocab, attention=args.attention,
                                     max_logit_shift=args.cap)
    params = [p for p in model.parameters() if p.requires_grad]
    optimizer = torch.optim.AdamW(params, lr=args.lr, weight_decay=0.01)
    history = []
    for epoch in range(args.epochs):
        model.train()
        order = torch.randperm(len(examples),
              generator=torch.Generator().manual_seed(args.seed + epoch)).tolist()
        losses = []
        for idx in order:
            item = examples[idx]
            graph = graph_of(item)
            optimizer.zero_grad(set_to_none=True)
            out = model(item["binder_h"], item["target_h"], item["base_logits"], graph)
            loss, _ = constrained_loss(out, item["base_logits"], item["labels"], item["mask"])
            if not torch.isfinite(loss):
                raise FloatingPointError("Nonfinite training loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 1.0, error_if_nonfinite=True)
            optimizer.step()
            losses.append(float(loss.detach()))
        val_rows = evaluate(model, cache["val"])
        score = sum(r["fused_nll"] for r in val_rows) / len(val_rows)
        history.append({"epoch": epoch + 1,
                        "train_loss": sum(losses) / len(losses),
                        "dev_macro_nll": score})
        print(json.dumps({"stage": "epoch", "seed": args.seed,
                          "attention": args.attention, **history[-1]}), flush=True)
    rows = evaluate(model, cache["val"])
    keys = ("esm_nll", "fused_nll", "shuffled_target_nll", "esm_top1",
            "fused_top1", "mean_utility", "mean_abs_shift", "max_abs_shift")
    means = {key: sum(r[key] for r in rows) / len(rows) for key in keys}
    result = {
        "status": "SOURCE_ONLY_TRAINED_DEVELOPMENT_NOT_EXTERNAL_VALIDATION",
        "architecture": "V57 capped residual: frozen official ESM-2 8M layer3 + trainable GATv2 + confidence router",
        "attention": args.attention, "seed": args.seed, "epochs": args.epochs,
        "lr": args.lr, "cap": args.cap, "train_n": len(examples),
        "dev_n": len(rows), "manifest_sha256": cache["manifest_sha256"],
        "esm_checkpoint": cache["esm_checkpoint"],
        "metric": "masked native sequence NLL, not affinity or binding",
        "selection": "final epoch fixed in advance",
        "protected_holdout_accessed": False,
        "baseline_is_exact_identity_when_correction_disabled": True,
        "counterfactual": "target feature roll; not pose-realistic",
        "trainable_parameters": sum(p.numel() for p in params),
        "means": means, "rows": rows, "history": history,
        "elapsed_seconds": time.monotonic() - start,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    torch.save({"model": model.state_dict(), "metadata": {k: result[k] for k in
               ("attention", "seed", "epochs", "cap", "manifest_sha256",
                "architecture", "esm_checkpoint")}}, args.out.with_suffix(".pt"))
    print(json.dumps({"stage": "FINAL", "attention": args.attention,
                      "seed": args.seed, "means": means, "seconds": result["elapsed_seconds"]}), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--attention", choices=("gatv2", "mean"), default="gatv2")
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--epochs", type=int, default=2)
    p.add_argument("--lr", type=float, default=0.001)
    p.add_argument("--cap", type=float, default=0.15)
    p.add_argument("--expected-train", type=int, default=222)
    p.add_argument("--expected-val", type=int, default=62)
    p.add_argument("--manifest-sha256", default=None)
    run(p.parse_args())

