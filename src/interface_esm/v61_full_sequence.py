"""V61: complete-binder sequence learning and confidence-remasking refinement.

Works with official ESM-2 8M and the actual pretrained original
ProteinMPNN-CMLM geometric features. Uses LM-Design's central 'mask_predict'
idea: start every binder position unknown, repeatedly predict the full
sequence and re-mask the least certain residues with a shrinking budget.

This is an ESM-2 8M adaptation, not the original 650M checkpoint.
"""
from __future__ import annotations
import math
import torch
from torch.nn import functional as F

CANONICAL="ACDEFGHIKLMNPQRSTVWY"


def start_full_mask(labels, alphabet):
    if labels.ndim!=1 or labels.numel()==0:
        raise ValueError("Need a complete 1D binder sequence")
    return torch.cat((labels.new_tensor([alphabet.cls_idx]),
                      labels.new_full(labels.shape,alphabet.mask_idx),
                      labels.new_tensor([alphabet.eos_idx])))[None]


def training_mask(labels, alphabet, *, seed: int, index: int, epoch: int):
    """Train on a mix of 100%, 60%, and 30% binder masks."""
    total=int(labels.numel())
    generator=torch.Generator().manual_seed(seed*1000003+(epoch+1)*1021+index)
    proportion=(1.0,0.6,0.3)[(index+epoch)%3]
    n=max(1,math.ceil(total*proportion))
    positions=torch.randperm(total,generator=generator)[:n]
    mask=torch.zeros(total,dtype=torch.bool)
    mask[positions]=True
    input_ids=torch.cat((labels.new_tensor([alphabet.cls_idx]),
                         labels.clone(),labels.new_tensor([alphabet.eos_idx])))[None]
    input_ids[0,positions+1]=alphabet.mask_idx
    return input_ids,mask


def final_logits(model, tokens, row, structural, *, mode):
    if mode=="frozen_esm2":
        return model(tokens)["logits"]
    if mode in ("cmlm_only","cmlm_gatv2","cmlm_mean"):
        return model(tokens,row["target_h"],structural["binder_structure"],
                     _graph(row),structural["target_structure"])
    raise ValueError("Unknown sequence refinement model mode")


def _graph(row):
    from .graph import InterfaceGraph
    graph=InterfaceGraph(row["edge_index"],row["edge_features"],
                         row["n_target"],row["n_binder"])
    graph.validate()
    return graph


def refined_full_sequence(model, alphabet, row, structural, *,
                          mode: str, iterations: int = 5):
    """Predict EVERY binder residue using repeated full-chain mask-predict.

    Resembles LM-Design's skeptical confidence remasking but is a distinct
    8M implementation. No native labels, even indirectly, are used as input.
    All 20 canonical amino acids are considered at each position.
    """
    if not 1<=iterations<=20:
        raise ValueError("iterations must lie in 1..20")
    labels=row["labels"]
    n=int(labels.numel())
    if n<1:
        raise ValueError("Empty binder sequence")
    current=start_full_mask(labels,alphabet)
    canonical=torch.tensor([alphabet.get_idx(a) for a in CANONICAL],
                           dtype=torch.long)
    traces=[]
    outputs=[]
    for step in range(iterations):
        with torch.no_grad():
            logits=final_logits(model,current,row,structural,mode=mode)[0,1:-1]
            normalized=logits[:,canonical].softmax(-1)
            best_probability,best=normalized.max(-1)
            predicted=canonical[best]
            next_tokens=current.clone()
            next_tokens[0,1:-1]=predicted
            mask_count=0
            if step+1<iterations:
                # Confidence-based "skeptical" remasking across ENTIRE binder.
                mask_count=max(1,math.floor(n*(1.0-(step+1)/iterations)))
                lowest=best_probability.argsort()[:mask_count]
                next_tokens[0,lowest+1]=alphabet.mask_idx
            traces.append({"iteration":step+1,
                           "residues_proposed":n,
                           "positions_to_remask":mask_count,
                           "confidence_mean":float(best_probability.mean()),
                           "unmasked_after_pass":n-mask_count})
            current=next_tokens
            outputs.append(predicted.detach().clone())
    if (current[0,1:-1]==alphabet.mask_idx).any():
        raise AssertionError("Last iteration must decode complete binder")
    return {
        "sequence_tokens":current[0,1:-1].detach().clone(),
        "trace":traces,
        "first_pass_tokens":outputs[0],
        "steps":iterations,
    }


def full_reconstruction_metrics(predictions, labels):
    if predictions.shape!=labels.shape:
        raise ValueError("Result must predict entire binder")
    return float((predictions==labels).float().mean())


def masked_train_loss(logits, baseline_logits, labels, mask, *,
                      kl_weight=0.1, harm_weight=0.2):
    masked=torch.nonzero(mask).flatten()
    if masked.numel()==0:raise ValueError("Training example had zero masks")
    ref=baseline_logits[0,masked+1]
    fused=logits[0,masked+1]
    native=labels[masked]
    nll=F.cross_entropy(fused,native)
    kl=F.kl_div(fused.log_softmax(-1),ref.softmax(-1),reduction="batchmean")
    with torch.no_grad():base_ce=F.cross_entropy(ref,native,reduction="none")
    new_ce=F.cross_entropy(fused,native,reduction="none")
    worsening=F.relu(new_ce-base_ce).square().mean()
    return nll+kl_weight*kl+harm_weight*worsening,{
        "masked_nll":float(nll.detach()),
        "kl":float(kl.detach()),
        "worsening":float(worsening.detach()),
    }
