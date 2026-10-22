"""V52 structural feasibility probe on historical PINDER PILOT VALIDATION only.

Real experimentally determined complex coordinates and real pretrained ESM-2 8M,
but NONBIOLOGICAL SYNTHETIC mutation-response inputs. This probes input
compatibility, 3D topology and architectural causality only; it does NOT
measure binding or prove response transfer.
"""
import argparse,json,torch
from pathlib import Path
from interface_esm.oriented_graph import build_oriented_interface_graph
from interface_esm.graph import build_interface_graph
from interface_esm.v49_internal_adapter import V49ConditionedInterfaceESM
from interface_esm.evidence_conditioned_adapter import EvidenceConditionedGATv2,EvidenceResponsePanel

def get_backbone(record,key):
    b=torch.tensor(record[key]["backbone"],dtype=torch.float32)
    mask=torch.tensor(record[key]["atom_mask"],dtype=torch.bool)
    if b.shape[1:]!=(3,3) or not mask.all():
        raise ValueError("Missing backbone atoms: no silent residue removal/offset")
    if len(record[key]["sequence"])!=len(b):
        raise ValueError("Sequence and structural coordinates are not aligned")
    return b

def synthetic_probe_panel(length,graph,seed):
    rng=torch.Generator().manual_seed(seed)
    scores=torch.zeros(length,20);avail=torch.zeros(length,20,dtype=torch.bool)
    # Only positions that actually receive at least one graph message.
    indices=sorted(set(graph.edge_index[1].tolist()))
    for j in indices[:min(24,len(indices))]:
        slots=torch.randperm(20,generator=rng)[:4]
        scores[j,slots]=torch.randn(4,generator=rng)
        avail[j,slots]=True
    confidence=avail.any(-1).float()*.8
    return EvidenceResponsePanel(scores,avail,confidence)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    data=json.loads((a.repo/"results/pilot_manifest.json").read_text())["payload"]["records"]
    val=[r for r in data if r["split"]=="val"]
    assert len(val)==5
    records=[]
    torch.set_num_threads(2)
    for i,r in enumerate(val):
        t=get_backbone(r,"target")
        b=get_backbone(r,"binder")
        oriented=build_oriented_interface_graph(t,b)
        old=build_interface_graph(t[:,1],b[:,1])
        if not torch.equal(oriented.edge_index,old.edge_index):
            raise AssertionError("Graph contacts changed unexpectedly")
        records.append({"example_id":r["example_id"],"n_target":len(t),
                        "n_binder":len(b),"contacts":oriented.edge_index.shape[1],
                        "receivers_with_contacts":int(oriented.edge_index[1].unique().numel()),
                        "oriented_edge_width":oriented.edge_features.shape[1],
                        "same_contacts_as_ca_only":True})
    # Actual frozen pretrained ESM inference only on the shortest VALIDATION record.
    best=min(val,key=lambda r:len(r["target"]["sequence"])+len(r["binder"]["sequence"]))
    import esm
    torch.manual_seed(606)
    model,alphabet=esm.pretrained.esm2_t6_8M_UR50D()
    wrapper=V49ConditionedInterfaceESM(model,
        EvidenceConditionedGATv2(model.embed_dim,edge_dim=31),after_layer=3)
    b=get_backbone(best,"binder");t=get_backbone(best,"target")
    graph=build_oriented_interface_graph(t,b)
    convert=alphabet.get_batch_converter()
    _,_,bt=convert([("binder",best["binder"]["sequence"])])
    _,_,tt=convert([("target",best["target"]["sequence"])])
    panel=synthetic_probe_panel(len(b),graph,606)
    with torch.no_grad():
        wrapper.adapter.gate.fill_(.3)
        wrapper.adapter.evidence_residual_gate.fill_(.85)
        baseline=wrapper(bt,tt,graph,None)
        conditioned=wrapper(bt,tt,graph,panel)
        zero_panel=EvidenceResponsePanel(panel.scores,panel.available,torch.zeros_like(panel.reliability))
        confidence_zero=wrapper(bt,tt,graph,zero_panel)
    observed_effect=(conditioned-baseline).abs()
    result={
      "claim_type":"STRUCTURAL SOFTWARE FEASIBILITY ONLY",
      "source":"historical PINDER pilot validation records; original project sealed final holdout never accessed",
      "mutation_memory":"deterministic RANDOM synthetic numbers, not V49, no assay evidence",
      "reference":{"example_id":best["example_id"],"n_target":len(t),"n_binder":len(b),
                   "contact_edges":int(graph.edge_index.shape[1]),
                   "n_evidence_receiver_rows":int(panel.available.any(-1).sum().item())},
      "all_five_validation_graphs":records,
      "real_esm2_8m":{
        "internal_conditioning_changed_logits":bool(observed_effect.max().item()>1e-7),
        "max_abs_logit_delta":float(observed_effect.max().item()),
        "mean_abs_logit_delta":float(observed_effect.mean().item()),
        "zero_confidence_reproduced_unconditioned":bool(torch.allclose(confidence_zero,baseline,atol=1e-6))
      },
      "not_tested":["biological binding affinity","real mutation-response transfer",
                    "structure-prediction confidence","de novo success","new architecture novelty"],
    }
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
if __name__=="__main__":main()
