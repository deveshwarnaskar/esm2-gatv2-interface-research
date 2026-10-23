"""V62 target registration sensitivity: does structural-key GATv2 matter?

Same pretrained CMLM initialization, ESM2 tokens and target sequence.
Compare GATv2 per-residue output with the *target CMLM structural node
features cyclically shifted* while retaining the native contact graph.
This is a computational negative control, NOT a physical wrong pose.
No holdout, no source model selection, no changes to trained parameters.
"""
import argparse,json,time,torch
from pathlib import Path
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import CMLMReferenceFusion,init_tokens,CANONICAL

def run(args):
    torch.set_num_threads(2);torch.manual_seed(20261024)
    esm=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    structures=torch.load(args.cmlm_features,map_location="cpu",weights_only=False)
    init=torch.load(args.cmlm_initial,map_location="cpu",weights_only=False)
    checkpoint=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    lm,alphabet=load_small_esm2()
    net=CMLMReferenceFusion(lm,mode=checkpoint["metadata"]["arm"]).attach_alphabet(alphabet)
    net.language.after_layer=checkpoint["metadata"].get("after_layer",lm.num_layers)
    missing,unexpected=net.load_state_dict(checkpoint["adapter_and_router"],strict=False)
    expected={k for k in net.state_dict() if k.startswith("language.backbone.")}
    if set(missing)!=expected or unexpected:
        raise ValueError("Checkpoint did not match")
    net.eval()
    rows=[]
    with torch.no_grad():
        for r in esm["val"]:
            id_=r["example_id"]
            features=structures["split"]["val"][id_]
            proposal=init["split"]["val"][id_]
            input_=init_tokens(proposal["sequence"],alphabet)
            normal=net(input_,r,features,proposal["logits_20"])
            corrupted={**features,
                "target_structure":torch.roll(features["target_structure"],shifts=max(1,r["n_target"]//3),dims=0)}
            shifted=net(input_,r,corrupted,proposal["logits_20"])
            p=normal["probs"];q=shifted["probs"]
            iface=torch.zeros(len(proposal["sequence"]),dtype=torch.bool)
            iface[r["edge_index"][1].unique()]=True
            rows.append({
              "id":id_,"family":r["family"],"n":len(proposal["sequence"]),
              "n_interface":int(iface.sum()),
              "mean_abs_proba_change":float((p-q).abs().mean()),
              "mean_abs_proba_change_interface":float((p[iface]-q[iface]).abs().mean()),
              "max_abs_proba_change":float((p-q).abs().max()),
              "changed_top1_all":int((p.argmax(-1)!=q.argmax(-1)).sum()),
              "changed_top1_interface":int((p[iface].argmax(-1)!=q[iface].argmax(-1)).sum()),
              "mean_abs_gating_change":float((normal["gate"]-shifted["gate"]).abs().mean()),
            })
    n=sum(r["n"] for r in rows)
    iface=sum(r["n_interface"] for r in rows)
    summary={
       "arm":checkpoint["metadata"]["arm"],
       "injection_after_layer":net.language.after_layer,
       "target_structural_nodes_cyclically_misregistered":True,
       "real_physical_wrong_pose":False,
       "mean_abs_prob_change":sum(r["mean_abs_proba_change"]*r["n"] for r in rows)/n,
       "mean_abs_prob_change_interface":sum(r["mean_abs_proba_change_interface"]*r["n_interface"] for r in rows)/iface,
       "any_top1_changed":sum(r["changed_top1_all"] for r in rows),
       "interface_top1_changed":sum(r["changed_top1_interface"] for r in rows),
       "n_binder_residues":n,"n_contact_residues":iface,
       "max_abs_prob_change":max(r["max_abs_proba_change"] for r in rows),
       "negative_control_not_proof_of_binding":True,
    }
    args.out.write_text(json.dumps({"summary":summary,"rows":rows},indent=2)+"\n")
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--cmlm-features",type=Path,required=True)
    p.add_argument("--cmlm-initial",type=Path,required=True)
    p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
