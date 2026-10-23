"""Fit internal GATv2 at ESM-2 layer 3; train-only source-derived split.

The frozen ESM-2 8M is run live for every masked binder sequence. The graph
updates the layer-3 states *before* layers 4-6 and the LM head.
Target layer-3 embeddings and original ESM base logits are cache-only for
speed; mask indices are identical across arms. Original holdout sealed.
"""
from __future__ import annotations
import argparse
import json
import math
import random
import time
from pathlib import Path

import torch
from torch.nn import functional as F
from interface_esm.graph import InterfaceGraph
from interface_esm.model import load_small_esm2
from interface_esm.v58_interlayer import InterlayerRegisteredGraph, RegisteredInterlayerESM, guarded_sequence_loss


def graph_of(row):
    g = InterfaceGraph(row["edge_index"], row["edge_features"], row["n_target"], row["n_binder"])
    g.validate()
    return g


def tokens_of(row, model):
    labels, mask = row["labels"], row["mask"]
    if labels.ndim != 1 or labels.shape != mask.shape or mask.dtype != torch.bool:
        raise ValueError("Expected original masked binder label vector [Nb]")
    tokens = labels.clone()
    tokens[mask] = model.mask_idx
    return torch.cat((torch.tensor([model.cls_idx]), tokens,
                      torch.tensor([model.eos_idx])))[None, :]


def score_masked(logits, row):
    chosen = row["mask"].nonzero().flatten()
    z = logits[0, chosen + 1]
    y = row["labels"][chosen]
    return float(F.cross_entropy(z, y)), float((z.argmax(-1) == y).float().mean())


def evaluate(net, items, *, shuffle=False):
    net.eval()
    rows = []
    with torch.no_grad():
        for row in items:
            g = graph_of(row)
            target = row["target_h"]
            if shuffle:
                target = target.roll(max(1, g.n_target // 3), 0)
            logits = net(tokens_of(row, net.backbone), target, g)
            loss, top1 = score_masked(logits, row)
            base = row["base_logits"][row["mask"]]
            native = row["labels"][row["mask"]]
            baseline = float(F.cross_entropy(base, native))
            base_acc = float((base.argmax(-1) == native).float().mean())
            rows.append({
                "id": row["example_id"], "family": row["family"],
                "n_masked": int(row["mask"].sum()),
                "fused_nll": loss, "fused_top1": top1,
                "esm_nll": baseline, "esm_top1": base_acc,
                "mean_router": float(net.adapter.last_diagnostics["mean_utility"]),
                "relative_latent_change": float(net.adapter.last_diagnostics["mean_relative_change"]),
            })
    return rows


def run(args):
    begin = time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    cache = torch.load(args.cache, map_location="cpu", weights_only=False)
    if not all(k in cache for k in ("manifest_sha256", "train", "val")):
        raise ValueError("Invalid source-only feature cache")
    if (len(cache["train"]), len(cache["val"])) != (222, 62):
        raise ValueError("Refuse changed historical development split")
    if cache["manifest_sha256"] != "59eed864168e2c571f23dc5311ee1e79b2e6d6b208b489406b328f03600e3272":
        raise ValueError("Refuse unknown manifest digest")
    backbone, alphabet = load_small_esm2()
    backbone.eval()
    adapter = InterlayerRegisteredGraph(backbone.embed_dim,
                                        attention=args.attention,
                                        probe_cf=args.probe_cf,
                                        max_relative_change=args.cap)
    net = RegisteredInterlayerESM(backbone, adapter, after_layer=3)
    optim = torch.optim.AdamW(adapter.parameters(), lr=args.lr, weight_decay=0.01)
    params = list(adapter.parameters())
    # Prove cached baseline uses exactly same masked native binder input.
    with torch.no_grad():
        item = cache["val"][0]
        original = backbone(tokens_of(item, backbone))["logits"][0, 1:-1]
        if not torch.allclose(original, item["base_logits"], atol=2e-5, rtol=1e-5):
            raise ValueError("Cached ESM-2 baseline does not match live masked-token forward")
    history = []
    for epoch in range(args.epochs):
        net.train()
        order = torch.randperm(222, generator=torch.Generator().manual_seed(
            args.seed+epoch)).tolist()
        losses = []
        for idx in order:
            item = cache["train"][idx]
            g = graph_of(item)
            optim.zero_grad(set_to_none=True)
            fused = net(tokens_of(item, backbone), item["target_h"], g)
            loss, metrics = guarded_sequence_loss(fused, item["base_logits"],
                                                   item["labels"], item["mask"],
                                                   kl_weight=args.kl,
                                                   guard_weight=args.guard)
            if not torch.isfinite(loss):
                raise FloatingPointError("V58 nonfinite loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params, 1.0, error_if_nonfinite=True)
            optim.step()
            losses.append(float(loss.detach()))
        dev = evaluate(net, cache["val"])
        avg = sum(r["fused_nll"] for r in dev)/len(dev)
        history.append({"epoch": epoch+1, "train_loss": sum(losses)/len(losses),
                        "dev_nll": avg})
        print(json.dumps({"stage":"epoch","seed":args.seed,
                          "attention":args.attention,**history[-1]}),flush=True)
    dev = evaluate(net, cache["val"])
    shuffled = evaluate(net, cache["val"], shuffle=True)
    if [x["id"] for x in dev] != [x["id"] for x in shuffled]:
        raise AssertionError("Unmatched target registration pairs")
    for x,y in zip(dev,shuffled):
        x["target_shuffled_nll"] = y["fused_nll"]
    keys = ("esm_nll","esm_top1","fused_nll","fused_top1","target_shuffled_nll",
            "mean_router","relative_latent_change")
    means = {key: sum(x[key] for x in dev)/len(dev) for key in keys}
    report={
        "status":"INTERNAL_ESM2_GATV2_TRAINED_SOURCE_DEVELOPMENT_ONLY",
        "architecture":"frozen official ESM2 8M + layer3 registered-geometry-routed GATv2",
        "graph_location":"transformer layer3 output before ESM layers4-6 and LM head",
        "metric":"masked interface residue reconstruction, NOT binding affinity",
        "seed":args.seed,"epochs":args.epochs,"lr":args.lr,
        "attention":args.attention,"cap":args.cap,"probe_cf":args.probe_cf,
        "kl_weight":args.kl,"guard_weight":args.guard,
        "train":222,"val":62,"trainable_params":sum(p.numel() for p in params),
        "manifest_sha256":cache["manifest_sha256"],
        "fixed_masks":"same 15% cached masked binder positions and original ESM2 logits",
        "checkpoint_selection":"fixed last epoch; no best seed/epoch tuning",
        "shuffled_target_interpretation":"target-identity registration diagnostic, not a physical wrong-pose control",
        "original_validation_test_and_final_holdout_scored":False,
        "means":means,"history":history,"rows":dev,
        "elapsed_s":time.monotonic()-begin,
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    torch.save({"adapter":adapter.state_dict(),"metadata":{
        "arch":"v58_registered_interlayer","seed":args.seed,"attention":args.attention,
        "cap":args.cap,"probe_cf":args.probe_cf,
        "manifest_sha256":cache["manifest_sha256"],"esm":"esm2_t6_8M_UR50D",
        "after_layer":3
    }},args.out.with_suffix(".pt"))
    print(json.dumps({"stage":"FINAL","seed":args.seed,"attention":args.attention,
                      "means":means,"duration_s":report["elapsed_s"]}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--epochs",type=int,default=2)
    p.add_argument("--lr",type=float,default=.0005)
    p.add_argument("--cap",type=float,default=.12)
    p.add_argument("--kl",type=float,default=.25)
    p.add_argument("--guard",type=float,default=.5)
    p.add_argument("--attention",choices=("gatv2","mean"),default="gatv2")
    p.add_argument("--no-probe-cf",action="store_false",dest="probe_cf")
    p.set_defaults(probe_cf=True)
    run(p.parse_args())

