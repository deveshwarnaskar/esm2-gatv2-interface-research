#!/usr/bin/env python3
"""Context-aware ACST + pretrained sequence LM residual calibration baseline.
This is an explicitly NEW comparison baseline, NOT a published model reproduction,
NOT a modification of frozen V49. Outer target outcomes are scored only after
source-only hyperparameter selection; no external protected holdout access.
"""
from __future__ import annotations
import argparse,json,sys
from pathlib import Path
import numpy as np
from compare_v49_jun import public_loader,DATA_SHA,PARTNER_SHA,hash_file,external_scores,bootstrap_diff

LAMBDAS=(0.0,0.1,1.0,10.0,100.0,1000.0)

def calibrated_residual(base,labels,z,anchors,lam):
    a=np.array(anchors,dtype=int)
    zz=np.asarray(z[a],dtype=float)
    r=np.asarray(labels[a]-base[a],dtype=float)
    zz=zz-zz.mean()
    r=r-r.mean()
    beta=float(np.dot(zz,r)/(np.dot(zz,zz)+lam)) if np.dot(zz,zz)+lam>0 else 0.0
    return base+beta*(z-float(z[a].mean()))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--workbook",type=Path,required=True)
    p.add_argument("--replay",type=Path,required=True)
    p.add_argument("--lm-scores",type=Path,required=True)
    p.add_argument("--lm-provenance",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    repo=a.repo.resolve()
    assert hash_file(a.workbook)==DATA_SHA and hash_file(repo/"audit_sources/v49/jun_partners.tsv")==PARTNER_SHA
    frozen=json.loads(a.replay.read_text())
    assert frozen["scientific_mode"]=="FROZEN" and frozen["gate_permutations"]==5000
    meta=json.loads(a.lm_provenance.read_text())
    assert meta["calibration_labels_used"]==0 and not meta["assay_outcomes_seen_during_inference"]
    assert meta["predictions_sha256"]==hash_file(a.lm_scores)
    seqs,wt,targets,keys,y,nall=public_loader(repo)(a.workbook,repo/"audit_sources/v49/jun_partners.tsv")
    assert len(keys)==294 and len(targets)==52
    sys.path.insert(0,str(repo/"src"))
    import v49_ra_sact_reference as model
    Y=y.T.astype(np.float64)
    z=external_scores(a.lm_scores,keys)
    z=(z-z.mean())/max(float(z.std()),1e-12)
    result=np.full(52,np.nan)
    sels={}
    for fold in range(6):
        src=[i for i in range(52) if i%6!=fold]
        held=[i for i in range(52) if i%6==fold]
        outer_acst,ranking=model.choose_acst(src,Y)
        # Training-only inner pseudo-targets: source contexts exclusively.
        innerpred=[]
        for jj in src:
            rest=[k for k in src if k!=jj]
            inner_ctx=model.build_context(Y,rest)
            acst=model.predict_acst(outer_acst,Y,Y[jj],inner_ctx)
            innerpred.append((jj,inner_ctx,acst))
        macro={}
        for lam in LAMBDAS:
            rho=[]
            for jj,ctx,acst in innerpred:
                pred=calibrated_residual(acst,Y[jj],z,ctx["anchors"],lam)
                rho.append(model.spearman(Y[jj,ctx["eval_idx"]],pred[ctx["eval_idx"]]))
            macro[lam]=float(np.mean(rho))
        chosen=max(LAMBDAS,key=lambda lam:(macro[lam],-LAMBDAS.index(lam)))
        ctx=model.build_context(Y,src)
        assert list(ctx["anchors"])==frozen["folds"][str(fold)]["anchors"]
        for jj in held:
            acst=model.predict_acst(outer_acst,Y,Y[jj],ctx)
            pred=calibrated_residual(acst,Y[jj],z,ctx["anchors"],chosen)
            eval_idx=ctx["eval_idx"]
            result[jj]=model.spearman(Y[jj,eval_idx],pred[eval_idx])
        sels[str(fold)]={"chosen_lambda":chosen,"source_only_inner_scores":{str(k):v for k,v in macro.items()},"acst_choice":str(outer_acst)}
        print("fold",fold,"lambda",chosen,"macro",float(np.mean(result[held])),flush=True)
    assert np.isfinite(result).all()
    ra=np.array([frozen["scores"]["RA_SACT"]["per_context"][t] for t in targets],dtype=float)
    acst=np.array([frozen["scores"]["ACST"]["per_context"][t] for t in targets],dtype=float)
    out={
       "model":meta["model"],"model_revision":meta["revision"],
       "baseline":"TRAINING_ONLY_SELECTED_ACST_PLUS_LM_ANCHOR_RIDGE_RESIDUAL",
       "fair_access_note":"Uses same 12 target calibration mutations and same related source landscapes as V49, plus pretrained LM scores; method is custom baseline not published external architecture.",
       "validation_note":"Lambda choice uses source contexts only; target held-out outcomes not used for selection or fitting.",
       "candidate_lambdas":list(LAMBDAS),
       "macro_spearman":float(result.mean()),
       "ra_sact_spearman":float(ra.mean()),
       "acst_spearman":float(acst.mean()),
       "ra_minus_lm_assisted":bootstrap_diff(ra,result),
       "lm_assisted_minus_acst":bootstrap_diff(result,acst),
       "per_context":dict(zip(targets,map(float,result))),
       "fold_details":sels,
       "protected_final_holdout_opened":False
    }
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:out[k] for k in ("model","macro_spearman","ra_sact_spearman","acst_spearman","ra_minus_lm_assisted","lm_assisted_minus_acst")},indent=2),flush=True)
if __name__=="__main__":main()
