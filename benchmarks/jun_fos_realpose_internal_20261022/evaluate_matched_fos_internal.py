#!/usr/bin/env python3
"""One real-structure FOS-context integration test.

PDB 1FOS experimental 3-D heterodimer template + measured JUN/FOS bZIP
mutation effects + frozen V49 sibling transfer + genuine frozen ESM-2 8M
and a pretrained target-interface GATv2 adapter.

Trains only a small calibration head and V49 conditioning gates on the
12 target-context V49 calibration mutation measurements; evaluates on
282 disjoint observed mutation responses. This is EXPLORATORY, NOT evidence
of improved de novo protein designs, and 1FOS contains C->S differences
from the assay constructs. The original protected holdout is untouched.
"""
from __future__ import annotations
import argparse, hashlib, json, sys, random
from pathlib import Path

import numpy as np
import torch
from torch import nn
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner

from interface_esm.graph import InterfaceGraph, build_interface_graph
from interface_esm.pose_registration_adapter import permute_edge_registration
from interface_esm.model import load_small_esm2
from interface_esm.v49_internal_adapter import (
    V49ConditionedInterfaceESM, V49InternalGATv2,
    panel_from_v49_predictions, AA_ORDER
)
import v49_ra_sact_reference as v49
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import (
    DATA_SHA, PARTNER_SHA, sha, load_jun_panels
)

torch.set_num_threads(2)


def mapped_chain(chain,reference:str):
    residues=[r for r in chain.get_residues() if r.id[0]==" " and "CA" in r]
    seq="".join(seq1(r.resname) for r in residues)
    aligner=PairwiseAligner()
    aligner.mode="local"
    aligner.match_score=3.
    aligner.mismatch_score=-2.
    aligner.open_gap_score=-9.
    aligner.extend_gap_score=-1.
    aligns=aligner.align(reference,seq)
    if len(aligns)==0: raise ValueError("No matching structural residues")
    alignment=aligns[0]
    index=alignment.indices
    coord={}
    mismatches=[]
    for refi,pdbi in zip(*index):
        if refi>=0 and pdbi>=0:
            coord[int(refi)]=torch.tensor(residues[int(pdbi)]["CA"].coord,dtype=torch.float32)
            if reference[int(refi)]!=seq[int(pdbi)]:
                mismatches.append({"assay_position_one_based":int(refi)+1,
                    "assay_residue":reference[int(refi)],
                    "pdb_residue":seq[int(pdbi)],
                    "pdb_residue_id":residues[int(pdbi)].id[1]})
    if len(coord)<29 or len(mismatches)>1:
        raise ValueError("Template alignment has too many mismatches / insufficient coverage")
    return coord,mismatches


def graph_from_pdb(path,wt,partner,keys,chain_target='E',chain_binder='F'):
    structure=PDBParser(QUIET=True).get_structure("1fos",str(path))
    m=structure[0]
    # Author first protein-DNA complex; E is FOS, F is JUN.
    tgt,tmismatch=mapped_chain(m[chain_target],partner)
    bind,bmismatch=mapped_chain(m[chain_binder],wt)
    positions={int(k[0])-1 for k in keys}
    if not positions.issubset(bind):
        raise ValueError("Some assayed JUN mutation positions lack mapped PDB coordinates")
    tt=sorted(tgt);bb=sorted(bind)
    g=build_interface_graph(torch.stack([tgt[i] for i in tt]),
                            torch.stack([bind[i] for i in bb]),cutoff=8.)
    src,dst=g.edge_index
    mapped=InterfaceGraph(torch.stack((torch.tensor(tt)[src],torch.tensor(bb)[dst])),
                          g.edge_features,n_target=len(partner),n_binder=len(wt))
    mapped.validate()
    return mapped,{
        "source":f"RCSB PDB {path.stem.upper()}, model 0, chains {chain_target}=partner, {chain_binder}=JUN",
        "assay_partner_length":len(partner),"assay_jun_length":len(wt),
        "resolved_target_ca":len(tt),"resolved_binder_ca":len(bb),
        "assayed_mutation_positions":len(positions),
        "assayed_positions_mapped":len(positions.intersection(bb)),
        "n_interface_edges_8A":mapped.edge_index.shape[1],
        "n_assayed_binder_positions_touching_target":len(
            positions.intersection(set(mapped.edge_index[1].tolist()))),
        "partner_assay_vs_pdb_mismatches":tmismatch,
        "jun_assay_vs_pdb_mismatches":bmismatch
    }


def mutation_indices(keys,alphabet):
    loc=torch.tensor([int(k[0]) for k in keys],dtype=torch.long)
    mut=torch.tensor([alphabet.get_idx(k[2]) for k in keys],dtype=torch.long)
    wt=torch.tensor([alphabet.get_idx(k[1]) for k in keys],dtype=torch.long)
    return loc,mut,wt


def logit_margin(logits,loc,mut,wt):
    # Known reference input! NOT the original masked-native-residue metric.
    x=logits[0]
    return x[loc,mut]-x[loc,wt]


def rank_score(x,y):
    return v49.spearman(np.asarray(x,dtype=float),np.asarray(y,dtype=float))


def topk(x,y,k):
    x=np.asarray(x);y=np.asarray(y)
    return float(len(set(np.argsort(-x)[:k]) & set(np.argsort(-y)[:k]))/k)


def ridge_residual(v49pred,margin,calidx,observed,lam=5.):
    center=float(np.mean(margin[calidx]))
    scale=max(float(np.std(margin[calidx])),1e-5)
    z=(margin-center)/scale
    design=np.column_stack((np.ones(len(calidx)),z[calidx]))
    res=observed[calidx]-v49pred[calidx]
    penalty=np.diag([.1,float(lam)])
    coef=np.linalg.solve(design.T@design+penalty,design.T@res)
    return v49pred+coef[0]+coef[1]*z,coef,center,scale


def calc_metrics(scores,Y,evals):
    v=scores[evals]
    actual=Y[evals]
    return {"spearman":rank_score(v,actual),
            "precision_at_5":topk(v,actual,5),
            "precision_at_10":topk(v,actual,10),
            "mae":float(np.mean(np.abs(v-actual)))}


def run(args):
    root=args.repo.resolve()
    public=Path(args.workbook)
    assert sha(public)==DATA_SHA
    assert sha(root/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
    seqs,wt,targets,keys,y,nall=load_jun_panels(public,root/"audit_sources/v49/jun_partners.tsv")
    assert y.shape==(294,52) and len(keys)==294
    Y=np.asarray(y.T,dtype=np.float64)
    target=targets.index(args.target)
    fold=target%6
    src=[i for i in range(52) if i%6!=fold]
    # Same source-only 6-fold scheme as the frozen V49 evaluation.
    policy=v49.fit_source_policy(Y[src],[seqs[targets[i]] for i in src],
                                 gate_seed=20261010+fold,
                                 gate_permutations=5000)
    anchor=np.asarray(policy.anchors,dtype=int)
    ev=np.asarray(policy.eval_indices,dtype=int)
    assert len(anchor)==12 and len(ev)==282 and not set(anchor)&set(ev)
    prediction=v49.predict_unseen_target(policy,Y[src],seqs[args.target],Y[target,anchor])
    assert len(prediction)==294
    muts=[(int(pos)-1,w,a) for pos,w,a in keys]
    response=panel_from_v49_predictions(wt,muts,prediction)
    graph,meta=graph_from_pdb(args.pdb,wt,seqs[args.target],keys,chain_target=args.chain_target,chain_binder=args.chain_binder)
    assert graph.edge_index.shape[1]>0, "No real 3D protein contact edges"
    backbone,alphabet=load_small_esm2()
    backbone.requires_grad_(False).eval()
    convert=alphabet.get_batch_converter()
    _,_,toks_fos=convert([("partner",seqs[args.target])])
    _,_,toks_jun=convert([("JUN",wt)])
    loc,mut,wtidx=mutation_indices(keys,alphabet)
    with torch.no_grad():
        plain=logit_margin(backbone(toks_jun)["logits"],loc,mut,wtidx).numpy().copy()
    old=root/"results/pilot_checkpoints/gatv2-7/best.pt"
    checkpoint=torch.load(old,map_location="cpu",weights_only=True)
    original=checkpoint["adapter"]
    models={}
    trained_summaries={}
    cal_target=Y[target,anchor]
    y_true=Y[target]
    seq_ridge,seqcoef,center,scale=ridge_residual(prediction,plain,anchor,y_true)
    models["V49"]=np.array(prediction)
    models["ESM2_NATIVE_UNMASKED_LOGIT_MARGIN"]=plain
    models["V49_PLUS_ESM2_RIDGE_12"]=seq_ridge
    for seed in args.seeds:
        random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
        model=V49ConditionedInterfaceESM(
            backbone,V49InternalGATv2(backbone.embed_dim,edge_dim=16,hidden_dim=64),
            after_layer=3)
        model.adapter.load_state_dict({**model.adapter.state_dict(),**original})
        # freeze original GATv2 and random response matrices; only train gates
        # and a 2-parameter correction. With 12 anchors, fitting a large model
        # would be profoundly underdetermined.
        for param in model.adapter.parameters():
            param.requires_grad_(False)
        model.adapter.attention_condition_gate.requires_grad_(True)
        model.adapter.response_hidden_gate.requires_grad_(True)
        model.adapter.gate.requires_grad_(False)
        scalar=torch.nn.Parameter(torch.tensor(float(seqcoef[1]),dtype=torch.float32))
        bias=torch.nn.Parameter(torch.tensor(float(seqcoef[0]),dtype=torch.float32))
        optim=torch.optim.Adam([
            scalar,bias,model.adapter.attention_condition_gate,
            model.adapter.response_hidden_gate],lr=args.lr)
        p=torch.tensor(prediction,dtype=torch.float32)
        target_y=torch.tensor(cal_target,dtype=torch.float32)
        results=[]
        for step in range(args.steps):
            optim.zero_grad(set_to_none=True)
            logits=model(toks_jun,toks_fos,graph,response)
            margin=logit_margin(logits,loc,mut,wtidx)
            z=(margin-float(center))/float(scale)
            pred=p+bias+scalar*z
            train_err=(pred[anchor]-target_y).square().mean()
            regularizer=.10*(model.adapter.attention_condition_gate.square()+
                               model.adapter.response_hidden_gate.square())
            loss=train_err+regularizer
            loss.backward()
            optim.step()
            # Only anchor outcomes are used to report training loss.
            results.append(float(train_err.detach()))
        model.eval()
        with torch.no_grad():
            logits=model(toks_jun,toks_fos,graph,response)
            margin=logit_margin(logits,loc,mut,wtidx)
            z=(margin-float(center))/float(scale)
            out=(p+bias+scalar*z).detach().numpy()
            gates=[float(model.adapter.attention_condition_gate),
                   float(model.adapter.response_hidden_gate)]
        models[f"INTERNAL_SEED_{seed}"]=out
        # Read-only causal ablations of the SAME fitted state. No additional
        # outcome-dependent training, optimizer steps, or model selection.
        with torch.no_grad():
            without_response=model(toks_jun,toks_fos,graph,None)
            stripped_margin=logit_margin(without_response,loc,mut,wtidx)
            stripped=p.numpy()+float(bias.detach())+float(scalar.detach())*(
                (stripped_margin.numpy()-float(center))/float(scale))
            swapped=model(toks_jun,toks_fos,permute_edge_registration(graph),response)
            swapped_margin=logit_margin(swapped,loc,mut,wtidx)
            swapped_scores=p.numpy()+float(bias.detach())+float(scalar.detach())*(
                (swapped_margin.numpy()-float(center))/float(scale))
        models[f"INTERNAL_NO_V49_SEED_{seed}"]=stripped
        models[f"INTERNAL_GEOM_FEATURE_SHUFFLE_SEED_{seed}"]=swapped_scores
        trained_summaries[str(seed)]={"n_train_mutations":12,
                                     "mean_abs_score_change_from_v49_path":
                                          float(np.mean(np.abs(out[ev]-stripped[ev]))),
                                     "mean_abs_score_change_from_edge_feature_shuffling":
                                          float(np.mean(np.abs(out[ev]-swapped_scores[ev]))),
                                     "training_anchor_mse_start":results[0],
                                     "training_anchor_mse_end":results[-1],
                                     "attention_gate":gates[0],"response_hidden_gate":gates[1],
                                     "head_scalar":float(scalar.detach()),"head_bias":float(bias.detach()),
                                     "steps":args.steps}
        print("SEED",seed,"CAL_LOSS",results[0],results[-1],"GATES",gates,flush=True)
    evidence={
        "status":"REAL_JUN_PARTNER_STRUCTURAL_TEMPLATE_EXPLORATORY_COMPLETE",
        "not_de_novo":"Known-reference mutation ranking. No newly generated protein design, no prospective binding/stability result.",
        "structure":meta,
        "known_structure_mismatch_caveat":"A deposited structure is a template, not necessarily an exact assay construct; review the per-chain alignment report",
        "heldout_context":args.target,"source_folds_train_only":len(src),
        "fold":fold,"n_calibration":12,"n_heldout":282,
        "heldout_only_used_after_training":True,
        "response":"JUN/FOS BindingPCA experimental relative interaction scores; not stability",
        "original_frozen_holdout_unopened":True,
        "official_v49_unmodified":True,
        "n_esm2_trainable_weights":0,
        "architecture":"Original GATv2 weights loaded from historical checkpoint; V49 response embedded inside receiver GATv2 and intermediate pretrained ESM2",
        "arms":{name:calc_metrics(values,y_true,ev) for name,values in models.items()},
        "training":trained_summaries,
        "mutations_assayed":len(keys),
        "assay_data_sha256":sha(public),
        "pdb_file_sha256":sha(args.pdb),
        "seed_protocol":"Fixed steps and learning rate; all seeds reported, no heldout optimization",
        "warning":"Single partner known structure, structural-template mismatch and only 12 calibration labels; exploratory and not independent confirmation"
    }
    args.out.parent.mkdir(exist_ok=True,parents=True)
    args.out.write_text(json.dumps(evidence,indent=2,sort_keys=True)+"\n")
    print(json.dumps(evidence["arms"],indent=2),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--repo",type=Path,required=True)
    ap.add_argument("--workbook",type=Path,required=True)
    ap.add_argument("--pdb",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--target",type=str,default="FOS")
    ap.add_argument("--chain-target",type=str,default="E")
    ap.add_argument("--chain-binder",type=str,default="F")
    ap.add_argument("--seeds",type=int,nargs="+",default=[7,17,27])
    ap.add_argument("--steps",type=int,default=15)
    ap.add_argument("--lr",type=float,default=.015)
    run(ap.parse_args())