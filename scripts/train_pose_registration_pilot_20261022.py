#!/usr/bin/env python3
"""Train a new geometry-registration adapter ONLY on the historical tiny pilot train.

This is a mechanism-development smoke with a read-only 6-train/5-val pilot,
not a new independent benchmark. Does not touch test, the original protected
final holdout, the archived checkpoints, or frozen V49. Native ESM-2 8M is
frozen and consumes the updated residual after transformer layer 3.

No claim of novel mechanism: related V12-V18 registration controls are in repo.
"""
from __future__ import annotations
import argparse, copy, hashlib, json, math, random, sys
from pathlib import Path
import numpy as np
import torch
from interface_esm.model import load_small_esm2, InterfaceESM
from interface_esm.pose_registration_adapter import PoseRegistrationAdapter
from interface_esm.data.dataset import ComplexDataset
from interface_esm.objectives import masked_loss
from interface_esm.evaluation.metrics import score

torch.set_num_threads(2)


def eval_rows(m,ds,alphabet):
    m.eval()
    values=[]
    with torch.no_grad():
        for j in range(len(ds)):
            s=ds[j];x=s.example
            logits=m(x.binder_tokens,x.target_tokens,x.graph)
            stat=score(logits,x.labels,x.mask,alphabet)
            values.append({"example_id":s.example_id,"family":s.family,
                           "positions":x.mask.nonzero().flatten().tolist(),
                           "n_masked":stat["n_masked"],"nll":stat["nll"],
                           "top1":stat["top1"],"top5":stat["top5"]})
    return values


def run(args):
    torch.manual_seed(args.seed);np.random.seed(args.seed);random.seed(args.seed)
    root=args.repo.resolve()
    manifest=root/"results/pilot_manifest.json"
    backbone,alpha=load_small_esm2()
    m=InterfaceESM(backbone,PoseRegistrationAdapter(
        backbone.embed_dim,edge_dim=16,hidden_dim=64),after_layer=3)
    train=ComplexDataset(manifest,"train",alpha,mask_fraction=.15,mask_seed=2026,geometry="ca")
    val=ComplexDataset(manifest,"val",alpha,mask_fraction=.15,mask_seed=2026,geometry="ca")
    assert len(train)==6 and len(val)==5
    optimizer=torch.optim.AdamW(m.adapter.parameters(),lr=args.lr,weight_decay=.01)
    history=[];best=float("inf");best_state=None
    for epoch in range(args.epochs):
        m.train();train.epoch=epoch
        order=torch.randperm(len(train),generator=torch.Generator().manual_seed(args.seed+epoch)).tolist()
        for batchidx in range(0,len(order),2):
            batch=[train[i].example for i in order[batchidx:batchidx+2]]
            count=sum(int(x.mask.sum()) for x in batch)
            optimizer.zero_grad(set_to_none=True)
            for x in batch:
                logits=m(x.binder_tokens,x.target_tokens,x.graph)
                (masked_loss(logits,x.labels,x.mask)*int(x.mask.sum())/count).backward()
            torch.nn.utils.clip_grad_norm_(m.adapter.parameters(),1.0,error_if_nonfinite=True)
            optimizer.step()
        rows=eval_rows(m,val,alpha)
        nll=float(np.mean([r["nll"] for r in rows]))
        entry={"epoch":epoch+1,"val_macro_example_nll":nll,
               "base_gate":float(m.adapter.gate.detach()),
               "registration_gate":float(m.adapter.contrast_gate.detach())}
        history.append(entry)
        print(json.dumps({"seed":args.seed,**entry}),flush=True)
        if nll<best:
            best=nll
            best_state={k:v.detach().cpu().clone() for k,v in m.adapter.state_dict().items()}
    m.adapter.load_state_dict(best_state)
    rows=eval_rows(m,val,alpha)
    with torch.no_grad():
        baseline=[]
        for j in range(len(val)):
            s=val[j];x=s.example
            logits=backbone(x.binder_tokens)["logits"]
            baseline.append(score(logits,x.labels,x.mask,alpha)["nll"])
    checkpoint=args.out.with_suffix(".pt")
    checkpoint.parent.mkdir(parents=True,exist_ok=True)
    torch.save({"adapter":best_state,"seed":args.seed,"epochs":args.epochs,
                "manifest_split_used":["train","val"],
                "no_frozen_v49_change":True},checkpoint)
    report={
        "status":"PILOT_TRAINING_COMPLETE",
        "interpretation":"Historical tiny pilot 6 train 5 val, experimental geometry-registration architecture, not independent family confirmation or binding/design success",
        "arch":"ESM-2 8M + GATv2 + separate matched-geometry-registration residual gate",
        "manifest_file":"results/pilot_manifest.json",
        "train_examples":6,"val_examples":5,
        "split_test_not_read_for_fit_or_selection":True,
        "original_reserved_final_holdout_untouched":True,
        "seed":args.seed,"epochs":args.epochs,"lr":args.lr,
        "mean_val_nll":float(np.mean([r["nll"] for r in rows])),
        "mean_plain_esm_val_nll":float(np.mean(baseline)),
        "delta_vs_plain":float(np.mean([r["nll"]-b for r,b in zip(rows,baseline)])),
        "best_epoch":min(history,key=lambda d:d["val_macro_example_nll"])["epoch"],
        "history":history,"rows":rows,"checkpoint":str(checkpoint.name)
    }
    args.out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print("FINAL",args.seed,report["delta_vs_plain"],"BEST",report["best_epoch"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--epochs",type=int,default=3)
    p.add_argument("--lr",type=float,default=.001)
    run(p.parse_args())
