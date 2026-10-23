"""Matched LM-Design-inspired structural baseline vs + GATv2 interface branch.

NOT official LM-Design 650M reproduction. Uses a pretrained official CA-only
ProteinMPNN structure encoder plus ESM-2 8M structural cross-attention adapter.
Holdout prohibited; all examples are TRAIN-derived development only.
"""
from __future__ import annotations
import argparse,json,time,random
from pathlib import Path
import torch
from torch.nn import functional as F
from interface_esm.model import load_small_esm2
from interface_esm.v58_interlayer import InterlayerRegisteredGraph
from interface_esm.v59_lmdesign_adapter import LMDesignScaledAdapter, LMDesignScaledESM,masked_loss
from interface_esm.graph import InterfaceGraph


def row_graph(row):
    g=InterfaceGraph(row["edge_index"],row["edge_features"],
                     row["n_target"],row["n_binder"])
    g.validate()
    return g


def binder_tokens(row,backbone):
    ids=row["labels"].clone()
    ids[row["mask"]]=backbone.mask_idx
    return torch.cat((ids.new_tensor([backbone.cls_idx]),ids,
                      ids.new_tensor([backbone.eos_idx])))[None]


def evaluate(net,items,structures):
    net.eval()
    rows=[]
    with torch.no_grad():
        for r in items:
            graph=row_graph(r)
            s=structures[r["example_id"]]
            fused=net(binder_tokens(r,net.backbone),r["target_h"],
                      s["binder_structure"],graph,s["target_structure"])
            masked=r["mask"].nonzero().flatten()
            native=r["labels"][masked]
            z=fused[0,masked+1]
            base=r["base_logits"][masked]
            rows.append({
                "id":r["example_id"],"family":r["family"],
                "n_masked":int(masked.numel()),
                "baseline_nll":float(F.cross_entropy(base,native)),
                "fused_nll":float(F.cross_entropy(z,native)),
                "baseline_top1":float((base.argmax(-1)==native).float().mean()),
                "fused_top1":float((z.argmax(-1)==native).float().mean()),
                "mean_relative_change":net.adapter.last_stats["mean_relative_change"],
            })
    return rows


def run(args):
    torch.set_num_threads(2)
    random.seed(args.seed);torch.manual_seed(args.seed)
    started=time.monotonic()
    cache=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    structures=torch.load(args.structure_cache,map_location="cpu",weights_only=False)
    if cache["manifest_sha256"] != structures["manifest_sha256"]:
        raise ValueError("Mismatch between masked ESM inputs and pretrained structure source split")
    if (len(cache["train"]),len(cache["val"]))!=(222,62):
        raise ValueError("No nonhistorical/holdout records allowed")
    backbone,alphabet=load_small_esm2()
    backbone.eval()
    adapter=LMDesignScaledAdapter(backbone.embed_dim,use_graph=args.arm in ("lm_gatv2","lm_struct_gatv2","lm_struct_mean"),
                                  graph_position=("structure" if args.arm in ("lm_struct_gatv2","lm_struct_mean") else "query"),
                                  attention=("mean" if args.arm=="lm_struct_mean" else "gatv2"),
                                  max_relative_change=args.cap)
    net=LMDesignScaledESM(backbone,adapter)
    with torch.inference_mode():
        sample=cache["val"][0]
        ref=backbone(binder_tokens(sample,backbone))["logits"][0,1:-1]
        if not torch.allclose(ref,sample["base_logits"],atol=2e-5,rtol=1e-5):
            raise AssertionError("Rebuilt masked binder ESM forward is not identical to frozen cache")
    optimizer=torch.optim.AdamW(adapter.parameters(),lr=args.lr,weight_decay=.01)
    hist=[]
    for epoch in range(args.epochs):
        net.train()
        order=torch.randperm(222,generator=torch.Generator().manual_seed(args.seed+epoch)).tolist()
        trainloss=[]
        for idx in order:
            r=cache["train"][idx]
            geom=structures["split"]["train"][r["example_id"]]
            graph=row_graph(r)
            optimizer.zero_grad(set_to_none=True)
            logits=net(binder_tokens(r,backbone),r["target_h"],
                       geom["binder_structure"],graph,geom["target_structure"])
            loss,parts=masked_loss(logits,r["base_logits"],r["labels"],r["mask"],
                                  kl_weight=args.kl,guard_weight=args.guard)
            if not torch.isfinite(loss):raise FloatingPointError("Nonfinite LM-Design-style loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(adapter.parameters(),1.,error_if_nonfinite=True)
            optimizer.step()
            trainloss.append(float(loss.detach()))
        dev=evaluate(net,cache["val"],structures["split"]["val"])
        v=sum(r["fused_nll"] for r in dev)/len(dev)
        hist.append({"epoch":epoch+1,"train_loss":sum(trainloss)/len(trainloss),
                     "dev_nll":v})
        print(json.dumps({"stage":"epoch","arm":args.arm,"seed":args.seed,**hist[-1]}),flush=True)
    rows=evaluate(net,cache["val"],structures["split"]["val"])
    means={key:sum(r[key] for r in rows)/len(rows) for key in
           ("baseline_nll","fused_nll","baseline_top1","fused_top1","mean_relative_change")}
    out={
        "status":"LM_DESIGN_SCALED_ADAPTATION_NOT_OFFICIAL_REPRODUCTION",
        "source_code_provenance":"BytedProtein/ByProt dd279dc85f76ee2c28c819b71bf3911b90159f0a",
        "pretrained_structural_source":"Official CA-ProteinMPNN v_48_020; NOT LM-Design's ProteinMPNN-CMLM",
        "esm":"Official frozen esm2_t6_8M_UR50D (8M), not published 650M",
        "decoder":"cross-attention+bottleneck FFN after last ESM transformer, before LM head",
        "arm":args.arm,"includes_GATv2":args.arm in ("lm_gatv2","lm_struct_gatv2","lm_struct_mean"),
        "seed":args.seed,"epochs":args.epochs,"lr":args.lr,
        "train_count":222,"val_count":62,
        "trainable_parameters":sum(p.numel() for p in adapter.parameters()),
        "mask_split_sha256":cache["manifest_sha256"],
        "structure_weights_sha256":structures["weights_sha256"],
        "original_test_or_sealed_holdout_used":False,
        "claim":"native interface masked reconstruction, NOT de novo binding success",
        "fixed_epoch_no_val_model_selection":True,
        "means":means,"history":hist,"rows":rows,
        "seconds":time.monotonic()-started,
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    torch.save({"adapter":adapter.state_dict(),"metadata":{
        "arm":args.arm,"seed":args.seed,"epochs":args.epochs,
        "cap":args.cap,"esm":"esm2_t6_8M_UR50D",
        "structure_weights_sha256":structures["weights_sha256"],
        "source_split_sha256":cache["manifest_sha256"],
        "reference_type":"LM-Design scaled-down structural adapter"}
    },args.out.with_suffix(".pt"))
    print(json.dumps({"stage":"FINAL","arm":args.arm,"seed":args.seed,
                      "means":means,"seconds":out["seconds"]}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--structure-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--arm",choices=("lm_only","lm_gatv2","lm_struct_gatv2","lm_struct_mean"),default="lm_only")
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--epochs",type=int,default=2)
    p.add_argument("--lr",type=float,default=0.0005)
    p.add_argument("--cap",type=float,default=.15)
    p.add_argument("--kl",type=float,default=.2)
    p.add_argument("--guard",type=float,default=.3)
    run(p.parse_args())
