#!/usr/bin/env python3
"""Leave-one-structure-PARTNER-out training of internal V49+3D GATv2+ESM-2.

Uses true PDB structures for JUN:FOS, JUN:JUN and JUN:ATF2. Source model
learns from full measured mutation responses in the other TWO structure-known
contexts; the evaluation context provides only 12 source-derived V49 anchor
measurements. Its other 282 labels remain unavailable until evaluation.
ESM-2 8M is official and frozen; original GATv2 weights load from archived
pilot; newly connected V49 projections and gates train. Controlled CPU study.

EXPLORATORY: only 3 contexts in one protein family, all researched previously;
no prospective generalization, de novo design improvement or novelty claim.
"""
from __future__ import annotations
import argparse, json, random
from pathlib import Path
import numpy as np
import torch
from torch import nn
from interface_esm.model import load_small_esm2
from interface_esm.pose_registration_adapter import permute_edge_registration
from interface_esm.v49_internal_adapter import (
    V49InternalGATv2, V49ConditionedInterfaceESM, panel_from_v49_predictions)
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import (
    load_jun_panels, DATA_SHA, PARTNER_SHA, sha)
import v49_ra_sact_reference as v49
from evaluate_matched_fos_internal import (
    graph_from_pdb, mutation_indices, logit_margin, calc_metrics)

torch.set_num_threads(2)
STRUCTURES={
    "FOS": ("1fos.pdb","E","F"),
    "JUN": ("1jun.pdb","A","B"),
    "ATF2": ("1t2k.pdb","D","C"),
}


def run(args):
    root=args.repo.resolve()
    basedir=Path(__file__).resolve().parent
    assert sha(args.workbook)==DATA_SHA
    assert sha(root/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
    seqs,wt,targets,keys,y,nall=load_jun_panels(
        args.workbook,root/"audit_sources/v49/jun_partners.tsv")
    assert len(targets)==52 and len(keys)==294
    Y=y.T.astype(np.float64)
    pos={x:targets.index(x) for x in STRUCTURES}
    structured=list(STRUCTURES)
    background=[j for j in range(len(targets)) if j not in pos.values()]
    assert len(background)==49
    bpolicy=v49.fit_source_policy(Y[background],
                 [seqs[targets[j]] for j in background],
                 gate_seed=20261022,gate_permutations=5000)
    # Source training V49 pseudo-targets must not look at the held-out
    # STRUCTURE PARTNER's labels even as one of their sibling sources.
    train_info={}
    token_data={}
    backbone,alphabet=load_small_esm2()
    backbone.requires_grad_(False).eval()
    convert=alphabet.get_batch_converter()
    _,_,binder_tokens=convert([("JUN",wt)])
    loc,mut,wtidx=mutation_indices(keys,alphabet)
    with torch.no_grad():
        plain_margin=logit_margin(
          backbone(binder_tokens)["logits"],loc,mut,wtidx).numpy()
    centered=float(plain_margin.mean())
    spread=max(float(plain_margin.std()),1e-5)
    for name in structured:
        filename,chain_t,chain_b=STRUCTURES[name]
        graph,geom=graph_from_pdb(basedir/filename,wt,seqs[name],keys,
                                  chain_target=chain_t,chain_binder=chain_b)
        _,_,toks=convert([(name,seqs[name])])
        token_data[name]={"graph":graph,"target_tokens":toks,"geometry":geom}
    mutation_ids=[(int(p)-1,w,m) for p,w,m in keys]
    test_results={}
    for hold in structured:
        sources=[x for x in structured if x!=hold]
        # Every source mutation response label is allowed in training.
        # The *background* V49 source policy excludes all three structured
        # contexts, so even a pseudo-target source isn't in its own predictor.
        for name in sources:
            v=v49.predict_unseen_target(bpolicy,Y[background],seqs[name],
                                      Y[pos[name],np.asarray(bpolicy.anchors)])
            train_info[name]={"truth":torch.tensor(Y[pos[name]],dtype=torch.float32),
                              "v49":torch.tensor(v,dtype=torch.float32),
                              "panel":panel_from_v49_predictions(wt,mutation_ids,v)}
        # For target, all 51 other partner contexts are eligible, including
        # the two fully labeled structured source contexts; equal data budget.
        others=[j for j in range(52) if j!=pos[hold]]
        evalpolicy=v49.fit_source_policy(Y[others],
                     [seqs[targets[j]] for j in others],
                     gate_seed=20261010+pos[hold]%6,gate_permutations=5000)
        anchor=np.asarray(evalpolicy.anchors,dtype=int)
        ev=np.asarray(evalpolicy.eval_indices,dtype=int)
        assert len(anchor)==12 and len(ev)==282
        vhat=v49.predict_unseen_target(evalpolicy,Y[others],seqs[hold],
                                       Y[pos[hold],anchor])
        target_panel=panel_from_v49_predictions(wt,mutation_ids,vhat)
        # Source-only head initialization. This is not tuned to target test.
        X=np.vstack([
            np.column_stack((np.ones(294),(plain_margin-centered)/spread))
            for name in sources
        ])
        residual=np.concatenate([
            Y[pos[name]]-train_info[name]["v49"].numpy()
            for name in sources
        ])
        beta=np.linalg.solve(
            X.T@X+np.diag([.1,10.]),X.T@residual)
        predictions={"V49":vhat}
        metrics_source={}
        for seed in args.seeds:
            torch.manual_seed(seed)
            random.seed(seed)
            np.random.seed(seed)
            model=V49ConditionedInterfaceESM(
                backbone,V49InternalGATv2(backbone.embed_dim,16,64),after_layer=3)
            check=torch.load(root/"results/pilot_checkpoints/gatv2-7/best.pt",
                             map_location="cpu",weights_only=True)
            original=check["adapter"]
            model.adapter.load_state_dict({**model.adapter.state_dict(),**original})
            # Freeze original GATv2 projection tensors, train original base gate
            # and response-conditioning pathways, not frozen ESM-2.
            for param in model.adapter.parameters():
                param.requires_grad_(False)
            train_names=("gate","attention_condition_gate","response_hidden_gate")
            for name in train_names:
                getattr(model.adapter,name).requires_grad_(True)
            for layer in (model.adapter.response_embed,
                          model.adapter.response_hidden):
                for param in layer.parameters():param.requires_grad_(True)
            scalar=nn.Parameter(torch.tensor(float(beta[1]),dtype=torch.float32))
            bias=nn.Parameter(torch.tensor(float(beta[0]),dtype=torch.float32))
            params=list(p for p in model.adapter.parameters() if p.requires_grad)
            params.extend([scalar,bias])
            optim=torch.optim.AdamW(params,lr=args.lr,weight_decay=.01)
            history=[]
            for step in range(args.steps):
                model.train()
                optim.zero_grad(set_to_none=True)
                accum=0.0
                for name in sources:
                    data=train_info[name]
                    logits=model(binder_tokens,token_data[name]["target_tokens"],
                                 token_data[name]["graph"],data["panel"])
                    z=(logit_margin(logits,loc,mut,wtidx)-centered)/spread
                    pred=data["v49"]+bias+scalar*z
                    loss=(pred-data["truth"]).square().mean()/len(sources)
                    loss.backward()
                    accum+=float(loss.detach())
                reg=.005*sum(getattr(model.adapter,g).square()
                             for g in train_names)
                reg.backward()
                optim.step()
                history.append(accum)
            model.eval()
            with torch.no_grad():
                graph=token_data[hold]["graph"]
                target=token_data[hold]["target_tokens"]
                logits=model(binder_tokens,target,graph,target_panel)
                z=(logit_margin(logits,loc,mut,wtidx)-centered)/spread
                pred=(torch.tensor(vhat,dtype=torch.float32)+bias+scalar*z).numpy()
                # read-only ablations
                noresp=model(binder_tokens,target,graph,None)
                z0=(logit_margin(noresp,loc,mut,wtidx)-centered)/spread
                noresp_pred=(torch.tensor(vhat,dtype=torch.float32)+bias+scalar*z0).numpy()
                shuffled=model(binder_tokens,target,permute_edge_registration(graph),
                               target_panel)
                zwrong=(logit_margin(shuffled,loc,mut,wtidx)-centered)/spread
                wrong_pred=(torch.tensor(vhat,dtype=torch.float32)+bias+scalar*zwrong).numpy()
            predictions[f"SOURCE_TRAINED_SEED_{seed}"]=pred
            train_key=f"{hold}/seed_{seed}"
            metrics_source[train_key]={
                "train_contexts":sources,
                "n_supervised_train_mutation_rows":len(sources)*294,
                "target_calibration_mutation_rows":12,
                "steps":args.steps,"learning_rate":args.lr,
                "source_loss_start":history[0],"source_loss_end":history[-1],
                "source_model_gates":{g:float(getattr(model.adapter,g).detach())
                                      for g in train_names},
                "heldout_score_abs_diff_from_internal_V49_ablation":
                      float(np.mean(np.abs(pred[ev]-noresp_pred[ev]))),
                "heldout_score_abs_diff_from_geometry_feature_shuffle":
                      float(np.mean(np.abs(pred[ev]-wrong_pred[ev])))}
            print("TARGET",hold,"SEED",seed,"SOURCE_START_END",history[0],history[-1],
                  "HELDOUT_SPEARMAN",calc_metrics(pred,Y[pos[hold]],ev)["spearman"],
                  flush=True)
        # The simple rival can use the SAME 12 calibration examples.
        base=Y[pos[hold]]
        z=(plain_margin-centered)/spread
        Xcal=np.column_stack((np.ones(len(anchor)),z[anchor]))
        residual=base[anchor]-vhat[anchor]
        offset=np.linalg.solve(Xcal.T@Xcal+np.diag([.1,5.]),Xcal.T@residual)
        predictions["V49_PLUS_ESM2_RIDGE_12"]=vhat+offset[0]+offset[1]*z
        test_results[hold]={
            "n_source_contexts_V49_target":len(others),
            "n_background_contexts_V49_source_training":len(background),
            "heldout_mutations":len(ev),"calibration_mutations":len(anchor),
            "geometry":token_data[hold]["geometry"],
            "competing_arms":{
                name:calc_metrics(arr,base,ev) for name,arr in predictions.items()},
            "training":metrics_source,
        }
    evidence={
        "status":"THREE_REAL_STRUCTURES_SOURCE_TRAINED_INTERNAL_MODEL_EVALUATION",
        "task":"JUN mutation-response regression/ranking across FOS,JUN,ATF2 contexts",
        "not_de_novo":"No newly generated proteins; no claims about better binding or stability of novel designs",
        "outcome_test_access":"Target unseen 282 mutation labels read ONLY after training and prediction; source partners fully measured and used in training",
        "frozen_ESM2_checkpoint":"official esm2_t6_8M_UR50D",
        "original_GATv2_checkpoint":"results/pilot_checkpoints/gatv2-7/best.pt",
        "frozen_V49_code_changed":False,
        "original_reserved_final_holdout_opened":False,
        "method_warning":"Exploratory retrospective three-context posthoc source-trained evaluation; STRUCTURES do not represent fully matched original assay constructs",
        "training_config":{"steps":args.steps,"lr":args.lr,"seeds":args.seeds,
                           "trained_module":"original graph base gate, V49 graph attention gate, V49 hidden gate, V49 projections and scalar response head",
                           "two_source_partners_per_fold":True},
        "contexts":test_results
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(evidence,indent=2,sort_keys=True)+"\n")
    print("ALL RESULTS",json.dumps(
        {k:{name:d["spearman"] for name,d in v["competing_arms"].items()}
         for k,v in test_results.items()},indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--workbook",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--steps",type=int,default=15)
    p.add_argument("--lr",type=float,default=.003)
    p.add_argument("--seeds",type=int,nargs="+",default=[7])
    run(p.parse_args())
