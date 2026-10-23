"""V62 matched interface-weighted training with less suppressed adaptive CMLM mixing.

Purpose: test if stronger ESM2/graph learning with interface-aware loss yields
real progress on native recovery. Runs same protocol for GATv2, simple mean,
and no graph to distinguish attention-specific utility.

No final holdout. Historical repeated development is descriptive only.
"""
from __future__ import annotations
import argparse,json,time,random
from pathlib import Path
import torch
from torch.nn import functional as F
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import (
    CMLMReferenceFusion,init_tokens,refine_sequence,CANONICAL)


def training_loss(out,row,alphabet,*,interface_weight=3.,anchor=0.005,guard=0.3):
    true=torch.tensor([CANONICAL.index(alphabet.get_tok(int(x))) for x in row["labels"]],
                      dtype=torch.long)
    n=len(true)
    native_prob=out["probs"][torch.arange(n),true].clamp_min(1e-10)
    base_prob=out["cmlm_probs"][torch.arange(n),true].clamp_min(1e-10)
    observed=-native_prob.log()
    base=-base_prob.log().detach()
    interface=torch.zeros(n,dtype=torch.bool)
    interface[row["edge_index"][1].unique()]=True
    if not interface.any():
        raise ValueError("missing interface for training")
    weights=torch.where(interface,torch.tensor(float(interface_weight)),torch.tensor(1.))
    nll=(observed*weights).sum()/weights.sum()
    risk=(F.relu(observed-base).square()*weights).sum()/weights.sum()
    penalty=(out["gate"].square()*weights).sum()/weights.sum()
    total=nll+guard*risk+anchor*penalty
    return total,{"total":float(total.detach()),"nll":float(nll.detach()),
                  "risk":float(risk.detach()),"gate":float(out["gate"].mean().detach()),
                  "interface_gate":float(out["gate"][interface].mean().detach())}


def eval_all(net,alphabet,records,features,initial,*,steps=5):
    net.eval()
    rows=[]
    with torch.no_grad():
        for row in records:
            id_=row["example_id"]
            inp=initial[id_]
            outcome=refine_sequence(net,alphabet,row,features[id_],inp,iterations=steps)
            native="".join(alphabet.get_tok(int(x)) for x in row["labels"])
            start=inp["sequence"]
            after=outcome["sequence"]
            n=len(native)
            mask=torch.zeros(n,dtype=torch.bool)
            mask[row["edge_index"][1].unique()]=True
            contact=mask.nonzero().flatten().tolist()
            noncontact=(~mask).nonzero().flatten().tolist()
            def score(seq,positions):
                return (sum(seq[i]==native[i] for i in positions)/len(positions)
                        if positions else None)
            new_correct=sum(after[i]==native[i] and start[i]!=native[i] for i in range(n))
            new_wrong=sum(after[i]!=native[i] and start[i]==native[i] for i in range(n))
            rows.append({
                "id":id_,"family":row["family"],"n":n,"contacts":len(contact),
                "cmlm_recovery":score(start,range(n)),
                "refined_recovery":score(after,range(n)),
                "cmlm_interface":score(start,contact),
                "refined_interface":score(after,contact),
                "cmlm_elsewhere":score(start,noncontact),
                "refined_elsewhere":score(after,noncontact),
                "corrected_wrong_prior_positions":new_correct,
                "broke_right_prior_positions":new_wrong,
                "total_changed":sum(a!=b for a,b in zip(start,after)),
                "gate_final":outcome["iterations"][-1]["mean_fusion_weight"],
                "first_step":score(outcome["first_pass"],range(n)),
                "trace":outcome["iterations"],
            })
    def macro(key):
        vals=[r[key] for r in rows if r[key] is not None]
        return sum(vals)/len(vals) if vals else None
    scores={key:macro(key) for key in (
        "cmlm_recovery","refined_recovery","cmlm_interface","refined_interface",
        "cmlm_elsewhere","refined_elsewhere","corrected_wrong_prior_positions",
        "broke_right_prior_positions","total_changed","gate_final","first_step")}
    scores["total_residues"]=sum(r["n"] for r in rows)
    scores["total_interface_residues"]=sum(r["contacts"] for r in rows)
    scores["weighted_full_recovery"]=sum(r["refined_recovery"]*r["n"] for r in rows)/scores["total_residues"]
    return rows,scores


def run(args):
    t=time.monotonic()
    torch.set_num_threads(2)
    random.seed(args.seed);torch.manual_seed(args.seed)
    esm=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    geom=torch.load(args.cmlm_features,map_location="cpu",weights_only=False)
    orig=torch.load(args.cmlm_initial,map_location="cpu",weights_only=False)
    sha=esm["manifest_sha256"]
    if not (sha==geom["source_manifest_sha256"]==orig["source_manifest_sha256"]):
        raise ValueError("Source hash mismatch")
    if (len(esm["train"]),len(esm["val"]))!=(222,62):
        raise ValueError("Frozen source-derived train/development split changed")
    for split in ("train","val"):
        seq={r["example_id"] for r in esm[split]}
        if seq!=set(orig["split"][split]) or seq!=set(geom["split"][split]):
            raise ValueError("Mismatched example cohort")
    backbone,alpha=load_small_esm2()
    net=CMLMReferenceFusion(backbone,mode=args.arm).attach_alphabet(alpha)
    net.language.after_layer=args.inject_after_layer
    with torch.no_grad():
        net.confidence_gate[-1].bias.fill_(args.initial_gate_bias)
    params=[p for p in net.parameters() if p.requires_grad]
    opt=torch.optim.AdamW(params,lr=args.lr,weight_decay=0.01)
    history=[]
    for epoch in range(args.epochs):
        net.train()
        order=torch.randperm(222,generator=torch.Generator().manual_seed(args.seed+epoch)).tolist()
        metrics=[]
        for idx in order:
            row=esm["train"][idx]
            id_=row["example_id"]
            initial=orig["split"]["train"][id_]
            tokens=init_tokens(initial["sequence"],alpha)
            n=tokens.shape[1]-2
            gen=torch.Generator().manual_seed(args.seed*99991+idx+epoch*222)
            fraction=(0.,0.3,0.6,0.85)[(idx+epoch)%4]
            if fraction:
                hidden=torch.randperm(n,generator=gen)[:int(n*fraction)]
                tokens[0,hidden+1]=alpha.mask_idx
            opt.zero_grad(set_to_none=True)
            out=net(tokens,row,geom["split"]["train"][id_],initial["logits_20"])
            loss,stats=training_loss(out,row,alpha,
                  interface_weight=args.interface_weight,
                  guard=args.guard,anchor=args.anchor)
            if not torch.isfinite(loss):raise FloatingPointError("Nonfinite loss")
            loss.backward()
            torch.nn.utils.clip_grad_norm_(params,1.0,error_if_nonfinite=True)
            opt.step()
            metrics.append(stats)
        hist={"epoch":epoch+1,"mean_loss":sum(x["total"] for x in metrics)/len(metrics),
              "train_gate":sum(x["gate"] for x in metrics)/len(metrics),
              "train_interface_gate":sum(x["interface_gate"] for x in metrics)/len(metrics)}
        history.append(hist)
        print(json.dumps({"phase":"EPOCH","arm":args.arm,"seed":args.seed,
                          **hist,"seconds":round(time.monotonic()-t,1)}),flush=True)
    rows,dev=eval_all(net,alpha,esm["val"],
            geom["split"]["val"],orig["split"]["val"],steps=args.iterations)
    obj={
      "status":"V62_TRAINED_STRONGER_GATE_SOURCE_DERIVED_DEVELOPMENT_ONLY",
      "arm":args.arm,"seed":args.seed,
      "epochs":args.epochs,"after_layer":args.inject_after_layer,"initial_gate_bias":args.initial_gate_bias,
      "interface_weight":args.interface_weight,"anchor":args.anchor,
      "guard":args.guard,"lr":args.lr,
      "source_manifest_sha256":sha,"train_count":222,"dev_count":62,
      "structural_encoder_decoder":"Original pretrained ByProt CMLM",
      "sequence_lm":"Frozen official ESM2 8M",
      "trainable_params":sum(p.numel() for p in params),
      "five_pass_complete_sequence":True,
      "native_binder_tokens_used_as_model_input":False,
      "sealed_final_holdout_used":False,
      "reused_development_not_confirmatory":True,
      "metrics":dev,"training_history":history,"per_complex":rows,
      "elapsed_s":time.monotonic()-t
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    torch.save({"adapter_and_router":{k:v for k,v in net.state_dict().items() if
                         not k.startswith("language.backbone.")},
         "metadata":{
             "version":"v61_cmlm_anchored","arm":args.arm,
             "seed":args.seed,"epochs":args.epochs,"after_layer":args.inject_after_layer,
             "iterations":args.iterations,"esm":"esm2_t6_8M_UR50D",
             "source_manifest_sha256":sha,
             "original_cmlm_weights_sha256":geom["original_cmlm_checkpoint_sha256"],
             "v62_interface_gate_training":True,
             "graph_cutoff_A":float(esm.get("v62_graph_cutoff_A",8.0)),
         }},args.out.with_suffix(".pt"))
    print(json.dumps({"phase":"FINAL","arm":args.arm,"seed":args.seed,
                      "metrics":dev,"seconds":obj["elapsed_s"]}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",required=True,type=Path)
    p.add_argument("--cmlm-features",required=True,type=Path)
    p.add_argument("--cmlm-initial",required=True,type=Path)
    p.add_argument("--arm",required=True,choices=("cmlm_gatv2","cmlm_mean","cmlm_only"))
    p.add_argument("--seed",type=int,default=7)
    p.add_argument("--initial-gate-bias",type=float,default=-1.5)
    p.add_argument("--interface-weight",type=float,default=3.)
    p.add_argument("--anchor",type=float,default=0.005)
    p.add_argument("--guard",type=float,default=0.3)
    p.add_argument("--lr",type=float,default=0.0005)
    p.add_argument("--epochs",type=int,default=4)
    p.add_argument("--inject-after-layer",type=int,choices=(1,3,6),default=6)
    p.add_argument("--iterations",type=int,default=5)
    p.add_argument("--out",required=True,type=Path)
    run(p.parse_args())
