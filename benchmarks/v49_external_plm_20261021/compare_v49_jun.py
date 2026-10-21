#!/usr/bin/env python3
"""Offline JUN/bZIP V49 benchmark: public frozen data, no GitHub Actions or GPU.
Source-only fit is performed for each frozen outer fold, target evaluation is read
only after prediction. No architecture tuning and no protected holdout access.
Optional external CSV is a sequence-only reference, NOT matched-data-budget proof.
"""
from __future__ import annotations
import argparse, ast, csv, hashlib, json, math, re, sys, zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
import numpy as np

DATA_SHA = "05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236"
PARTNER_SHA = "681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da"
AAIDX = {a:i for i,a in enumerate("ACDEFGHIKLMNPQRSTVWY")}

def public_loader(repo: Path):
    path=repo/"scripts/experiments/run_v19_reference_kernel_jun_confirmation.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    names={"sha","finite","_col_index","iter_xlsx_rows","load_partner_table","load_jun_panels"}
    nodes=[n for n in tree.body if isinstance(n,(ast.FunctionDef,ast.AsyncFunctionDef)) and n.name in names]
    assert {n.name for n in nodes}==names
    env={"np":np,"csv":csv,"hashlib":hashlib,"math":math,"re":re,"zipfile":zipfile,
         "ET":ET,"defaultdict":defaultdict,"AAIDX":AAIDX,
         "DATA_SHA":DATA_SHA,"PARTNER_SHA":PARTNER_SHA}
    exec(compile(ast.Module(body=nodes,type_ignores=[]),str(path),"exec"),env)
    return env["load_jun_panels"]

def hash_file(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()

def external_scores(path, keys):
    with open(path,newline="",encoding="utf-8") as f:
        rdr=csv.DictReader(f)
        required={"position","wildtype","mutant","score"}
        if not required.issubset(rdr.fieldnames or []):
            raise ValueError("external CSV needs columns position,wildtype,mutant,score; model scores must be frozen before evaluating")
        vals={}
        for row in rdr:
            key=(int(row["position"]),row["wildtype"].strip().upper(),row["mutant"].strip().upper())
            if key in vals: raise ValueError("duplicate external mutation score: "+str(key))
            v=float(row["score"])
            if not math.isfinite(v):raise ValueError("nonfinite external score")
            vals[key]=v
    missing=set(keys)-set(vals)
    if missing: raise ValueError(f"external score coverage insufficient: {len(missing)} missing mutations")
    return np.array([vals[k] for k in keys],dtype=np.float64)

def bootstrap_diff(a,b,seed=20261010,repeats=10000):
    x=np.asarray(a)-np.asarray(b)
    rg=np.random.default_rng(seed)
    # Bootstrap held-out context identities (not individual variant rows).
    means=np.empty(repeats,dtype=np.float64)
    for j in range(repeats):means[j]=float(rg.choice(x,size=len(x),replace=True).mean())
    return {"mean":float(x.mean()),"ci95":list(map(float,np.quantile(means,[0.025,0.975]))),
            "wins":int((x>1e-12).sum()),"ties":int((np.abs(x)<=1e-12).sum()),"losses":int((x < -1e-12).sum())}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--repo",type=Path,required=True)
    ap.add_argument("--jun-workbook",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--external-csv",type=Path,default=None)
    ap.add_argument("--external-name",default="ESMC_SEQUENCE_ONLY")
    ap.add_argument("--gate-permutations",type=int,default=5000)
    args=ap.parse_args()
    repo=args.repo.resolve()
    if hash_file(args.jun_workbook)!=DATA_SHA:raise ValueError("JUN frozen workbook SHA-256 mismatch")
    partner_file=repo/"audit_sources/v49/jun_partners.tsv"
    if hash_file(partner_file)!=PARTNER_SHA:raise ValueError("partner table SHA-256 mismatch")
    sys.path.insert(0,str(repo/"src"))
    import v49_ra_sact_reference as model
    seqs,wt,targets,keys,y,nall=public_loader(repo)(args.jun_workbook,partner_file)
    if len(targets)!=52 or len(keys)!=294 or y.shape!=(294,52):raise ValueError("frozen evaluation geometry changed")
    Y=y.T.astype(np.float64)
    ext=external_scores(args.external_csv,keys) if args.external_csv else None
    arms=["RA_SACT","ACST","SACT","CONSENSUS","SEQUENCE_NEAREST"]
    if ext is not None:arms.append(args.external_name)
    out={arm:np.full(len(targets),np.nan) for arm in arms}
    folds={}
    for fold in range(6):
        held=[i for i in range(52) if i%6==fold]
        src=[i for i in range(52) if i%6!=fold]
        policy=model.fit_source_policy(Y[src],[seqs[targets[j]] for j in src],
                      gate_seed=20261010+fold,gate_permutations=args.gate_permutations)
        folds[str(fold)]={"gate":policy.gate,"selected":policy.chosen,
                          "anchors":list(policy.anchors),"heldout_contexts":[targets[i] for i in held]}
        src_profiles=Y[src]
        ctx=model._policy_context(policy,len(src))
        eval_idx=np.array(policy.eval_indices,dtype=int)
        for i in held:
            calibr=Y[i,np.array(policy.anchors,dtype=int)]
            target_vec=model.target_vector_from_calibration(Y.shape[1],policy.anchors,calibr)
            pred_ra=model.predict_unseen_target(policy,src_profiles,seqs[targets[i]],calibr)
            pred_acst=model.predict_acst(policy.acst_choice,src_profiles,target_vec,ctx)
            seqdist=np.array([model.normalized_sequence_distance(seqs[targets[i]],seqs[targets[j]]) for j in src])
            pred_sact=model.predict_sact_from_distances(policy.sact_choice,src_profiles,target_vec,ctx,seqdist)
            pred_con=policy.source_mean
            pred_near=src_profiles[int(np.argmin(seqdist))]
            candidates={"RA_SACT":pred_ra,"ACST":pred_acst,"SACT":pred_sact,
                         "CONSENSUS":pred_con,"SEQUENCE_NEAREST":pred_near}
            if ext is not None:candidates[args.external_name]=ext
            obs=Y[i,eval_idx]
            for arm,pred in candidates.items():
                out[arm][i]=model.spearman(obs,np.asarray(pred)[eval_idx])
        print("completed fold",fold,"gate",policy.gate["eligible"],"selected",policy.chosen["family"],flush=True)
    if not all(np.isfinite(v).all() for v in out.values()):raise RuntimeError("missing predictions")
    result={
      "status":"REAL_DATA_CPU_BENCHMARK_COMPLETE",
      "scientific_mode":"FROZEN" if args.gate_permutations==5000 else "QUICK_DIAGNOSTIC_NON_PUBLICATION",
      "source_branch":"research/v49-final-rc-sol-20261013",
      "source_commit": "d824cd2",
      "public_workbook_sha256":hash_file(args.jun_workbook),
      "partner_table_sha256":hash_file(partner_file),
      "geometry":{"contexts":len(targets),"matched_mutations":len(keys),"anchors":12,"evaluation_variants":282},
      "gate_permutations":args.gate_permutations,
      "scores":{a:{"macro_spearman":float(v.mean()),"per_context":dict(zip(targets,map(float,v)))}for a,v in out.items()},
      "paired_differences_vs_RA_SACT":{a:bootstrap_diff(out["RA_SACT"],v)for a,v in out.items() if a!="RA_SACT"},
      "folds":folds,
      "external_model_invoked":False,
      "external_score_file_supplied":str(args.external_csv) if args.external_csv else None,
      "external_score_note":"External scores are sequence-only diagnostics, not matched-calibration comparisons." if ext is not None else "No ESMC or other PLM scores supplied; do not claim an external model win.",
      "protected_final_holdout_opened":False,
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps({"mode":result["scientific_mode"],"metrics":{a:round(d["macro_spearman"],8)for a,d in result["scores"].items()},"output":str(args.output)},indent=2))
if __name__=="__main__":main()
