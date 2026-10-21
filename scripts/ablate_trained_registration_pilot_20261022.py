#!/usr/bin/env python3
"""Read-only 3-seed ablation of NEW pose-registration adapter on pilot VAL only."""
import argparse,json,sys
from pathlib import Path
import torch,numpy as np
from interface_esm.model import load_small_esm2,InterfaceESM
from interface_esm.pose_registration_adapter import PoseRegistrationAdapter
from interface_esm.data.dataset import ComplexDataset
from interface_esm.evaluation.metrics import score

torch.set_num_threads(2)


def get_scores(model,val,alphabet):
    model.eval()
    with torch.no_grad():
        return np.array([
            score(model(s.example.binder_tokens,s.example.target_tokens,s.example.graph),
                  s.example.labels,s.example.mask,alphabet)["nll"]
            for s in (val[i] for i in range(len(val)))
        ])

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    root=a.repo.resolve()
    backbone,alpha=load_small_esm2()
    backbone.requires_grad_(False).eval()
    val=ComplexDataset(root/"results/pilot_manifest.json","val",alpha,
        mask_fraction=.15,mask_seed=2026,geometry="ca")
    assert len(val)==5
    result={}
    with torch.no_grad():
        plain=[score(backbone(s.example.binder_tokens)["logits"],
                      s.example.labels,s.example.mask,alpha)["nll"] for s in (val[i] for i in range(len(val)))]
    for seed in (7,17,27):
        model=InterfaceESM(backbone,PoseRegistrationAdapter(backbone.embed_dim,edge_dim=16,hidden_dim=64),after_layer=3)
        cp=torch.load(root/f"results/pose_registration_train_seed{seed}.pt",map_location="cpu",weights_only=True)
        assert cp["seed"]==seed and cp["manifest_split_used"]==["train","val"]
        model.adapter.load_state_dict(cp["adapter"])
        model.eval()
        bg=float(model.adapter.gate.detach())
        cg=float(model.adapter.contrast_gate.detach())
        true=get_scores(model,val,alpha)
        with torch.no_grad():
            model.adapter.contrast_gate.zero_()
        minuscontrast=get_scores(model,val,alpha)
        with torch.no_grad():
            model.adapter.contrast_gate.fill_(cg)
            model.adapter.gate.zero_()
        minusbase=get_scores(model,val,alpha)
        result[str(seed)]={
          "n_val":len(val),"full_nll":float(true.mean()),"plain_esm_nll":float(np.mean(plain)),
          "no_registration_contrast_nll":float(minuscontrast.mean()),
          "no_ordinary_graph_path_nll":float(minusbase.mean()),
          "full_minus_no_contrast_nll":float((true-minuscontrast).mean()),
          "full_minus_no_base_nll":float((true-minusbase).mean()),
          "full_minus_plain_nll":float((true-np.asarray(plain)).mean()),
          "base_gate":bg,"contrast_gate":cg
        }
        print(seed,json.dumps(result[str(seed)]),flush=True)
    a.out.parent.mkdir(exist_ok=True,parents=True)
    a.out.write_text(json.dumps({
        "status":"REAL_PILOT_VALIDATION_NEW_ADAPTER_ABLATION",
        "interpretation":"Historical five-complex validation ablation, not an independent/holdout result",
        "only_split_scored":"val","protected_original_final_holdout_opened":False,
        "seeds":result},indent=2,sort_keys=True)+"\n")

if __name__=="__main__":
    main()
