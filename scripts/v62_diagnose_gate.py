"""V62 diagnosis: why does learned fusion ignore ESM2/GATv2?

Restores frozen official ESM-2 8M and compact trained V61 adapter. Computes
CMLM vs ESM probabilities for every residue, interface and noninterface,
fixed ungated mixture sweeps and controlled confidence-gate bias sweeps.

No training, no test/final holdout, no selecting a new published checkpoint.
"""
from __future__ import annotations
import argparse,json,math,time
from pathlib import Path
import torch
from torch.nn import functional as F
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import (CMLMReferenceFusion,
    CANONICAL,init_tokens,refine_sequence)
from interface_esm.graph import InterfaceGraph


def accuracy(yhat,y):return float((yhat==y).float().mean()) if y.numel() else None
def nll(prob,y):
    return float((-prob[torch.arange(len(y)),y].clamp_min(1e-9).log()).mean()) if len(y) else None

def run(args):
    torch.set_num_threads(2)
    t=time.monotonic()
    all_esm=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    structs=torch.load(args.cmlm_features,map_location="cpu",weights_only=False)
    initial=torch.load(args.cmlm_initial,map_location="cpu",weights_only=False)
    source=all_esm["manifest_sha256"]
    if structs["source_manifest_sha256"]!=source or initial["source_manifest_sha256"]!=source:
        raise ValueError("Different source")
    checkpoint=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    arm=checkpoint["metadata"]["arm"]
    if checkpoint["metadata"]["source_manifest_sha256"]!=source:
        raise ValueError("Checkpoint source mismatch")
    backbone,alphabet=load_small_esm2()
    net=CMLMReferenceFusion(backbone,mode=arm).attach_alphabet(alphabet)
    missing,unexpected=net.load_state_dict(checkpoint["adapter_and_router"],strict=False)
    expected=set(k for k in net.state_dict() if k.startswith("language.backbone."))
    if set(missing)!=expected or unexpected:raise ValueError("Invalid compact checkpoint")
    net.eval()
    outputs=[]
    all_pos=[]
    mix_alphas=(0.,0.025,0.05,0.1,0.25,0.5,0.75,1.)
    with torch.no_grad():
        for ri,row in enumerate(all_esm["val"]):
            id_=row["example_id"]
            cmlm=initial["split"]["val"][id_]
            n=len(cmlm["sequence"])
            out=net(init_tokens(cmlm["sequence"],alphabet),row,structs["split"]["val"][id_],
                    cmlm["logits_20"])
            gt=torch.tensor([CANONICAL.index(alphabet.get_tok(int(x)))
                             for x in row["labels"]],dtype=torch.long)
            edge=row["edge_index"]
            interface=torch.zeros(n,dtype=torch.bool)
            interface[edge[1].unique()]=True
            if not interface.any():raise ValueError("No interface")
            c=out["cmlm_probs"].detach()
            e=out["esm_probs"].detach()
            gate=out["gate"].detach()
            for pos in range(n):
                all_pos.append({
                    "complex":id_,"family":row["family"],"pos":pos,
                    "interface":bool(interface[pos]),
                    "native_index":int(gt[pos]),
                    "cmlm_right":bool(c[pos].argmax()==gt[pos]),
                    "esm_right":bool(e[pos].argmax()==gt[pos]),
                    "gate":float(gate[pos]),
                    "cmlm_conf":float(c[pos].max()),
                    "esm_conf":float(e[pos].max()),
                    "cmlm_true_prob":float(c[pos,gt[pos]]),
                    "esm_true_prob":float(e[pos,gt[pos]]),
                })
            stats={
                "id":id_,"family":row["family"],"n":n,
                "n_interface":int(interface.sum()),
                "gate_mean":float(gate.mean()),
                "gate_interface":float(gate[interface].mean()),
                "gate_elsewhere":float(gate[~interface].mean()) if (~interface).any() else None,
                "cmlm_top1":accuracy(c.argmax(-1),gt),
                "esm_top1":accuracy(e.argmax(-1),gt),
                "fusion_top1":accuracy(out["probs"].argmax(-1),gt),
                "cmlm_interface":accuracy(c[interface].argmax(-1),gt[interface]),
                "esm_interface":accuracy(e[interface].argmax(-1),gt[interface]),
                "fusion_interface":accuracy(out["probs"][interface].argmax(-1),gt[interface]),
                "fixed_mix":{str(w):{
                    "accuracy":accuracy(((1-w)*c+w*e).argmax(-1),gt),
                    "interface_accuracy":accuracy(((1-w)*c[interface]+w*e[interface]).argmax(-1),gt[interface]),
                    "nll":nll((1-w)*c+w*e,gt)
                } for w in mix_alphas},
            }
            outputs.append(stats)
            if (ri+1)%20==0:
                print(json.dumps({"step":"scanned","count":ri+1,"seconds":round(time.monotonic()-t,1)}),flush=True)
    def avg(vals):return sum(vals)/len(vals) if vals else None
    macro={k:avg([r[k] for r in outputs if r[k] is not None])
           for k in ("cmlm_top1","esm_top1","fusion_top1","cmlm_interface",
                     "esm_interface","fusion_interface","gate_mean","gate_interface",
                     "gate_elsewhere")}
    for weight in mix_alphas:
        macro[f"fixed_mix_{weight}_top1"]=avg([r["fixed_mix"][str(weight)]["accuracy"] for r in outputs])
        macro[f"fixed_mix_{weight}_nll"]=avg([r["fixed_mix"][str(weight)]["nll"] for r in outputs])
        macro[f"fixed_mix_{weight}_interface"]=avg([r["fixed_mix"][str(weight)]["interface_accuracy"] for r in outputs])
    counts={
        "total_residues":len(all_pos),
        "interface_residues":sum(int(x["interface"]) for x in all_pos),
        "CMLM_correct_ESM_wrong":sum(int(x["cmlm_right"] and not x["esm_right"]) for x in all_pos),
        "ESM_correct_CMLM_wrong":sum(int(x["esm_right"] and not x["cmlm_right"]) for x in all_pos),
        "both_correct":sum(int(x["esm_right"] and x["cmlm_right"]) for x in all_pos),
        "both_wrong":sum(int(not x["esm_right"] and not x["cmlm_right"]) for x in all_pos),
        "CMLM_wrong_ESM_right_interface":sum(int(x["interface"] and x["esm_right"] and not x["cmlm_right"]) for x in all_pos),
        "CMLM_right_ESM_wrong_interface":sum(int(x["interface"] and x["cmlm_right"] and not x["esm_right"]) for x in all_pos),
    }
    # Five-pass gate offset experiments on exactly the same pretrained V61 seed.
    # A simple intervention: offset the trainable final gate bias at inference.
    original=float(net.confidence_gate[-1].bias.detach()[0])
    five={}
    for bias_delta in args.bias_delta:
        with torch.no_grad():
            net.confidence_gate[-1].bias.fill_(original+bias_delta)
        rows=[]
        with torch.no_grad():
            for r in all_esm["val"]:
                id_=r["example_id"]
                seq=refine_sequence(net,alphabet,r,structs["split"]["val"][id_],
                    initial["split"]["val"][id_],iterations=5)
                expected="".join(alphabet.get_tok(int(x)) for x in r["labels"])
                match=sum(a==b for a,b in zip(seq["sequence"],expected))/len(expected)
                intf=torch.zeros(len(expected),dtype=torch.bool)
                intf[r["edge_index"][1].unique()]=True
                intscore=avg([a==b for k,(a,b) in enumerate(zip(seq["sequence"],expected)) if intf[k]])
                rows.append({"id":id_,"family":r["family"],"accuracy":match,
                             "interface_recovery":intscore,
                             "gate":seq["iterations"][-1]["mean_fusion_weight"],
                             "changed":sum(a!=b for a,b in zip(seq["sequence"],
                                       initial["split"]["val"][id_]["sequence"]))})
        five[str(bias_delta)]={
            "macro_full_recovery":avg([x["accuracy"] for x in rows]),
            "macro_interface_recovery":avg([x["interface_recovery"] for x in rows]),
            "macro_final_gate":avg([x["gate"] for x in rows]),
            "avg_changes_vs_original_CMLM":avg([x["changed"] for x in rows]),
            "rows":rows}
        print(json.dumps({"step":"bias_sweep","bias_delta":bias_delta,
             **{k:v for k,v in five[str(bias_delta)].items() if k!="rows"}}),flush=True)
    with torch.no_grad():net.confidence_gate[-1].bias.fill_(original)
    report={
        "name":"V62_DEVELOPMENT_DIAGNOSTIC_NO_HOLDOUT",
        "checkpoint":args.checkpoint.name,"arm":arm,"source_manifest_sha256":source,
        "macro_first_pass":macro,"residue_counts":counts,
        "iterative_gate_bias_sweep":five,
        "original_gate_bias":original,
        "model_changed_or_retrained":False,
        "model_selection_on_repeated_development_not_permitted":True,
        "experimental_affinity_test":False,
        "per_complex":outputs,
        "seconds":time.monotonic()-t,
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"FINAL":True,"counts":counts,"macro":macro,"seconds":report["seconds"]}),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--cmlm-features",type=Path,required=True)
    p.add_argument("--cmlm-initial",type=Path,required=True)
    p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--bias-delta",type=float,nargs="+",default=(0.,2.,4.,6.))
    run(p.parse_args())
