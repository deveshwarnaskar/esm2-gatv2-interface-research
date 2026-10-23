"""V62 contact graph analysis: attention capacity vs number of contacts.

When a binder residue has one target neighbor, GATv2 and mean aggregator
are exactly equivalent for that local neighborhood: softmax([s]) == [1].
Report degree distribution, graph gradient norm and learned attenuation.
"""
import argparse,json,torch
from pathlib import Path
from interface_esm.model import load_small_esm2
from interface_esm.v61_cmlm_fusion import CMLMReferenceFusion,init_tokens,native_loss


def run(args):
    torch.set_num_threads(2)
    d=torch.load(args.esm_cache,map_location="cpu",weights_only=False)
    geom=torch.load(args.struct,map_location="cpu",weights_only=False)
    cmlm=torch.load(args.cmlm,map_location="cpu",weights_only=False)
    checkpoint=torch.load(args.checkpoint,map_location="cpu",weights_only=False)
    backbone,alpha=load_small_esm2()
    net=CMLMReferenceFusion(backbone,mode="cmlm_gatv2").attach_alphabet(alpha)
    net.language.after_layer=checkpoint["metadata"].get("after_layer",6)
    missing,unexpected=net.load_state_dict(checkpoint["adapter_and_router"],strict=False)
    expected={k for k in net.state_dict() if k.startswith("language.backbone.")}
    assert set(missing)==expected and not unexpected
    degrees=[]
    for row in d["val"]:
        edges=row["edge_index"]
        count=torch.bincount(edges[1],minlength=row["n_binder"])
        degrees+=count.tolist()
    edges=[x for x in degrees if x>0]
    distribution={
        "total_binder_residues":len(degrees),
        "no_interchain_edges":sum(x==0 for x in degrees),
        "with_one_target_neighbor":sum(x==1 for x in degrees),
        "with_two_plus_target_neighbors":sum(x>=2 for x in degrees),
        "max_target_neighbors":max(degrees),
        "mean_neighbor_count_on_interface":sum(edges)/len(edges),
        "share_one_neighbor_among_interface":sum(x==1 for x in edges)/len(edges)
    }
    row=d["train"][0]
    pred=cmlm["split"]["train"][row["example_id"]]
    net.train()
    output=net(init_tokens(pred["sequence"],alpha),row,
        geom["split"]["train"][row["example_id"]],pred["logits_20"])
    loss,_=native_loss(output,row["labels"],alpha,anchor=0.005,guard=0.3)
    loss.backward()
    norms={}
    for n,p in net.named_parameters():
        if p.grad is not None and any(z in n for z in (
               "structure.graph.","structure.struct_to_hidden","structure.cross_attention",
               "confidence_gate")):
            norms[n]=float(p.grad.detach().norm())
    report={
        "graph_degree":distribution,
        "gradient_norm_by_component":norms,
        "trained_graph_gate_tanh":float(net.structure.graph.gate.tanh().detach()),
        "learned_structure_router_mean":net.structure.last_stats["mean_gate"],
        "learned_relative_latent_change":net.structure.last_stats["mean_relative_change"],
        "learned_probability_fusion_weight":float(output["gate"].mean().detach()),
        "graph_gradients_nonzero":any(v>0 for k,v in norms.items() if "structure.graph." in k),
        "checkpoint":args.checkpoint.name,
        "no_original_holdout":True
    }
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({"degree":distribution,"graph_grad_nonzero":report["graph_gradients_nonzero"],
                      "graph_gate":report["trained_graph_gate_tanh"],
                      "latent_relative_change":report["learned_relative_latent_change"],
                      "fusion_gate":report["learned_probability_fusion_weight"],
                      "grad_examples":{k:v for k,v in norms.items() if "graph." in k}},indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--esm-cache",type=Path,required=True)
    p.add_argument("--struct",type=Path,required=True)
    p.add_argument("--cmlm",type=Path,required=True)
    p.add_argument("--checkpoint",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
