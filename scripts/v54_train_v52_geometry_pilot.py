"""Train the V52 geometry pathway with frozen official ESM-2 (CPU pilot).

Uses historical 6 TRAIN and 5 VALIDATION PINDER complexes only.
NO measured V49 response panels, NO TEST, NO sealed holdout.
When response is absent, V52 is its geometry GATv2 baseline: NOT a novel V49 result.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import random
import time
from pathlib import Path

import torch
from interface_esm.data.dataset import ComplexDataset, read_manifest
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.evidence_conditioned_adapter import EvidenceConditionedGATv2
from interface_esm.v49_internal_adapter import V49ConditionedInterfaceESM
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.model import InterfaceESM
from interface_esm.objectives import masked_loss


def oriented_graphs(dataset, arch):
    if arch == 'gatv2_ca_baseline':
        return [x.graph for x in dataset.examples]
    graphs = []
    for pair, x in zip(dataset.pairs, dataset.examples):
        if not bool(pair.binder.atom_mask.all()) or not bool(pair.target.atom_mask.all()):
            raise ValueError("Missing backbone atoms: no silent alignment changes.")
        graph = build_oriented_interface_graph(pair.target.backbone, pair.binder.backbone)
        if not torch.equal(graph.edge_index, x.graph.edge_index):
            raise ValueError("Oriented graph contact indices differ from fixed baseline.")
        graphs.append(graph)
    return graphs


def forward_model(wrapper, bt, tt, graph):
    if isinstance(wrapper, V49ConditionedInterfaceESM):
        return wrapper(bt, tt, graph, None)
    return wrapper(bt, tt, graph)


def evaluate(wrapper, backbone, dataset, graphs):
    wrapper.eval()
    rows = []
    with torch.no_grad():
        for i in range(len(dataset)):
            s = dataset[i]
            x = s.example
            plain = backbone(x.binder_tokens)["logits"]
            adapted = forward_model(wrapper, x.binder_tokens, x.target_tokens, graphs[i])
            n = int(x.mask.sum().item())
            rows.append({
                "example_id": s.example_id,
                "family": s.family,
                "n_masked": n,
                "plain_esm2_nll": float(masked_loss(plain, x.labels, x.mask).item()),
                "v52_geometry_only_nll": float(masked_loss(adapted, x.labels, x.mask).item()),
                "native_minus_plain_nll": float(
                    (masked_loss(adapted, x.labels, x.mask) -
                     masked_loss(plain, x.labels, x.mask)).item()
                ),
            })
    return rows


def run(args):
    start = time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed)
    torch.manual_seed(args.seed)
    root = args.repo.resolve()
    manifest = root / "results/pilot_manifest.json"
    doc = read_manifest(manifest)
    counts = {x: sum(r["split"] == x for r in doc["payload"]["records"])
              for x in ["train", "val"]}
    if counts != {"train": 6, "val": 5}:
        raise ValueError(f"Pilot split changed: {counts}")
    import esm
    backbone, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model = V49ConditionedInterfaceESM(
        backbone,
        EvidenceConditionedGATv2(backbone.embed_dim, edge_dim=31),
        after_layer=3,
    )
    if args.arch == 'gatv2_ca_baseline':
        model = InterfaceESM(backbone, CrossInterfaceAdapter(backbone.embed_dim, edge_dim=16, attention='gatv2'), after_layer=3)
    train = ComplexDataset(manifest, "train", alphabet, mask_fraction=.15,
                           mask_seed=2026, geometry="ca")
    val = ComplexDataset(manifest, "val", alphabet, mask_fraction=.15,
                         mask_seed=2026, geometry="ca")
    graphs_train, graphs_val = oriented_graphs(train, args.arch), oriented_graphs(val, args.arch)
    initial = {k: v.detach().clone() for k,v in model.adapter.state_dict().items()}
    opt = torch.optim.AdamW(model.adapter.parameters(), lr=args.lr, weight_decay=.01)
    baseline_rows = evaluate(model, backbone, val, graphs_val)
    best = float("inf")
    best_state = None
    history = []
    print(json.dumps({"stage":"start", "arch":args.arch, "seed":args.seed, "counts":counts,
                      "initial_val_nll":sum(r["v52_geometry_only_nll"] for r in baseline_rows)/5,
                      "n_trainable":sum(p.numel() for p in model.adapter.parameters() if p.requires_grad),
                      "measured_v49_evidence":False}),flush=True)

    for epoch in range(args.epochs):
        model.train()
        train.epoch = epoch
        order = torch.randperm(len(train),generator=torch.Generator().manual_seed(
            args.seed+epoch)).tolist()
        losses=[]
        for idx in order:
            x = train[idx].example
            opt.zero_grad(set_to_none=True)
            logits = forward_model(model, x.binder_tokens, x.target_tokens, graphs_train[idx])
            loss = masked_loss(logits, x.labels, x.mask)
            if not torch.isfinite(loss):
                raise FloatingPointError("Non-finite train loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.adapter.parameters(), 1.0,
                                           error_if_nonfinite=True)
            opt.step()
            losses.append(float(loss.detach().item()))
        val_rows = evaluate(model, backbone, val, graphs_val)
        macro = sum(r["v52_geometry_only_nll"] for r in val_rows)/len(val_rows)
        entry = {"epoch":epoch+1, "mean_train_nll":sum(losses)/len(losses),
                 "macro_val_nll":macro,
                 "geometry_gate":float(model.adapter.gate.detach()),
                 "evidence_gate":float(model.adapter.evidence_residual_gate.detach()) if hasattr(model.adapter,"evidence_residual_gate") else None}
        history.append(entry)
        print(json.dumps({"stage":"epoch","seed":args.seed,**entry}),flush=True)
        if macro < best:
            best, best_state = macro, {k:v.detach().cpu().clone()
                                      for k,v in model.adapter.state_dict().items()}
    model.adapter.load_state_dict(best_state)
    rows=evaluate(model, backbone, val, graphs_val)
    mean_plain=sum(r["plain_esm2_nll"] for r in rows)/len(rows)
    mean_adapt=sum(r["v52_geometry_only_nll"] for r in rows)/len(rows)
    changed=max(float((best_state[k]-initial[k]).abs().max().item())
                for k in initial if torch.is_floating_point(initial[k]))
    active_params = sum(p.numel() for p in model.adapter.parameters() if p.grad is not None)
    inactive_params = sum(p.numel() for p in model.adapter.parameters() if p.grad is None)
    report = {
        "status":"TRAINED_GEOMETRY_PILOT_ONLY",
        "claim":"No evidence-conditioned V49 training, no de novo design, no biological or publication claim",
        "architecture":args.arch,
        "data":"Historical PINDER pilot train/val only; test and sealed holdout untouched",
        "train_examples":len(train),"validation_examples":len(val),
        "manifest_sha256":doc["sha256"],"seed":args.seed,"epochs":args.epochs,
        "learning_rate":args.lr,"history":history,
        "initial_mean_validation_nll":sum(r["v52_geometry_only_nll"] for r in baseline_rows)/len(baseline_rows),
        "best_epoch":min(history,key=lambda e:e["macro_val_nll"])["epoch"],
        "mean_plain_esm2_validation_nll":mean_plain,
        "mean_trained_v52_geometry_validation_nll":mean_adapt,
        "delta_vs_esm2":mean_adapt-mean_plain,
        "max_adapter_param_change_from_initial":changed,"active_gradient_params_last_train_step":active_params,"inactive_gradient_params_last_train_step":inactive_params,
        "evidence_residual_gate":float(model.adapter.evidence_residual_gate.detach()) if hasattr(model.adapter,"evidence_residual_gate") else None,
        "geometry_gate":float(model.adapter.gate.detach()),
        "rows":rows,
        "elapsed_seconds":time.monotonic()-start,
    }
    if changed <= 0:
        raise AssertionError("No trainable parameter changed")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    ckpt=args.out.with_suffix(".pt")
    torch.save({"adapter":best_state,"seed":args.seed,"manifest_sha256":doc["sha256"],
                "evidence_evaluated":False,"original_holdout_touched":False},ckpt)
    report["checkpoint_file"]=ckpt.name
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"stage":"FINAL","seed":args.seed,"delta_vs_esm2":report["delta_vs_esm2"],
                      "best_epoch":report["best_epoch"],"elapsed_seconds":report["elapsed_seconds"]}),flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,default=Path("."))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--epochs",type=int,default=3)
    p.add_argument("--lr",type=float,default=.001)
    p.add_argument("--arch",choices=["v52_oriented","gatv2_ca_baseline"],default="v52_oriented")



    run(p.parse_args())
