#!/usr/bin/env python3
"""Exploratory REAL protein-complex pilot validation diagnostic, NOT final test.

Checks if the *already-trained* legacy ESM-2+GATv2 adapter benefits
from the native geometry-to-target-residue feature registration versus a
per-receiver, degree-matched shuffled edge-feature control.

The shuffled control preserves graph topology and the feature multisets per
binder receiver; it does not represent a physically plausible docked pose.
This script does not train, read any protected final holdout, or claim de novo
binder effectiveness. Loads official pretrained ESM-2 8M and archived pilot
GATv2 checkpoints; uses fixed val masks from the existing pilot manifest.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path
from dataclasses import replace
import numpy as np
import torch
from interface_esm.model import load_small_esm2, InterfaceESM
from interface_esm.adapter import CrossInterfaceAdapter
from interface_esm.pose_registration_adapter import permute_edge_registration
from interface_esm.data.dataset import ComplexDataset
from interface_esm.evaluation.metrics import score

torch.set_num_threads(2)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--repo",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--seeds",type=int,nargs="+",default=[7,17,27])
    a=ap.parse_args()
    root=a.repo.resolve()
    import esm
    backbone,alphabet=load_small_esm2()
    backbone.requires_grad_(False).eval()
    manifest=root/"results/pilot_manifest.json"
    # Original val only. Explicitly reject any attempt to request test.
    val=ComplexDataset(manifest,"val",alphabet,mask_fraction=.15,mask_seed=2026,cutoff=8.,geometry="ca")
    assert len(val)==5
    samples=[val[i] for i in range(len(val))]
    lines=[]
    stats={}
    with torch.inference_mode():
        plain={}
        for s in samples:
            x=s.example
            plain[s.example_id]=score(backbone(x.binder_tokens)["logits"],x.labels,x.mask,alphabet)["nll"]
        for seed in a.seeds:
            ckpt=root/f"results/pilot_checkpoints/gatv2-{seed}/best.pt"
            state=torch.load(ckpt,map_location="cpu",weights_only=True)
            cfg=state["config"]
            assert cfg["attention"]=="gatv2" and cfg.get("geometry","ca")=="ca"
            assert cfg["mask_seed"]==2026 and cfg["after_layer"]==3
            assert cfg["backbone"]=="esm2_t6_8M_UR50D"
            model=InterfaceESM(backbone,CrossInterfaceAdapter(backbone.embed_dim,
                       edge_dim=16,hidden_dim=cfg["hidden_dim"],attention="gatv2"),
                       after_layer=3)
            model.adapter.load_state_dict(state["adapter"])
            model.eval()
            per=[]
            for s in samples:
                x=s.example
                correct=score(model(x.binder_tokens,x.target_tokens,x.graph),
                              x.labels,x.mask,alphabet)["nll"]
                distorted_graph=permute_edge_registration(x.graph)
                distorted=score(model(x.binder_tokens,x.target_tokens,distorted_graph),
                                x.labels,x.mask,alphabet)["nll"]
                changed= int((distorted_graph.edge_features!=x.graph.edge_features).any(-1).sum().item())
                zeros=replace(x.graph,edge_features=torch.zeros_like(x.graph.edge_features))
                no_edge_distance=score(model(x.binder_tokens,x.target_tokens,zeros),
                            x.labels,x.mask,alphabet)["nll"]
                per.append({
                    "example_id":s.example_id,"family":s.family,
                    "masked_positions":x.mask.nonzero().flatten().tolist(),
                    "n_masked":int(x.mask.sum().item()),
                    "n_edges":int(x.graph.edge_index.shape[1]),
                    "n_registration_shuffled_edges":changed,
                    "plain_esm2_nll":plain[s.example_id],
                    "true_geometry_nll":correct,
                    "matched_feature_shuffle_nll":distorted,
                    "zero_edge_feature_nll":no_edge_distance,
                    "true_minus_plain_nll":correct-plain[s.example_id],
                    "true_minus_shuffled_nll":correct-distorted
                })
            stats[str(seed)]={
                "n_examples":len(per),
                "mean_true_nll":float(np.mean([s["true_geometry_nll"] for s in per])),
                "mean_shuffled_nll":float(np.mean([s["matched_feature_shuffle_nll"] for s in per])),
                "mean_plain_nll":float(np.mean([s["plain_esm2_nll"] for s in per])),
                "mean_zero_edge_features_nll":float(np.mean([s["zero_edge_feature_nll"] for s in per])),
                "mean_true_minus_shuffled_nll":float(np.mean([s["true_minus_shuffled_nll"] for s in per])),
                "n_nontrivial_shuffled_examples":sum(s["n_registration_shuffled_edges"]>0 for s in per),
                "checkpoint_gate":float(model.adapter.gate.detach().item()),
                "rows":per
            }
            print("seed",seed,"mean true_minus_shuffled_nll",
                  stats[str(seed)]["mean_true_minus_shuffled_nll"],"gate",stats[str(seed)]["checkpoint_gate"],flush=True)
    result={
       "status":"REAL_PILOT_VALIDATION_GEOMETRY_REGISTRATION_AUDIT",
       "scientific_interpretation":"Old 5-complex pilot exploratory diagnosis. NOT prospective, NOT validated design improvement.",
       "full_model":"archived trained official frozen ESM-2 8M + legacy target-interface GATv2 adapter",
       "control":"Within each receiving binder residue, cyclically permute edge feature rows; fixed graph edges, source residues, target sequences and masked binder labels. Not a physical wrong-docking pose.",
       "primary_sign":"true_geometry_nll - matched_feature_shuffle_nll < 0 would favor correct geometry",
       "only_split_scored":"val",
       "never_scored_protected_original_final_holdout":True,
       "did_not_train_or_change_any_checkpoint":True,
       "n_val_complexes":len(samples),
       "seeds":stats
    }
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print("OUTPUT",a.output,flush=True)


if __name__=="__main__":
    main()
