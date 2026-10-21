#!/usr/bin/env python3
"""Exploratory OHE+linear-ridge few-shot baseline inspired by ProteinNPT's
published linear OHE and zero-shot-covariate baseline family.
Not a run of the ProteinNPT non-parametric Transformer!
Uses ACST offset; 12 calibration labels per target; source-only hyperparam
selection, no sealed holdout, exact JUN mutation rows.
"""
from __future__ import annotations
import argparse,json,sys,csv
from pathlib import Path
import numpy as np
from compare_v49_jun import public_loader,DATA_SHA,PARTNER_SHA,hash_file,external_scores,bootstrap_diff
AA="ACDEFGHIKLMNPQRSTVWY"
LAMBDAS=(0.01,0.1,1.,10.,100.,1000.)
ROOT=Path("/mnt/d/RA_SACT_ExternalBenchmark_20261021")
def features(keys,seq,include_lm,external):
  X=np.zeros((len(keys),len(seq)*len(AA)),np.float64)
  idx={c:i for i,c in enumerate(AA)}
  for i,(p,w,m) in enumerate(keys):
    assert seq[p-1]==w
    X[i,(p-1)*20+idx[m]]=1.
  if include_lm:
    z=(external-external.mean())/max(float(external.std()),1.e-12)
    X=np.column_stack([X,z])
  return X
def ridge_residual(X,anc,y,base,lam):
  a=np.asarray(anc,int)
  xa=X[a]
  xm=xa.mean(0)
  xc=xa-xm
  residual=y[a]-base[a]
  mu=residual.mean()
  coef=np.linalg.solve(xc@xc.T+lam*np.eye(len(a)),residual-mu)
  return base+mu+(X-xm)@xc.T@coef
def main():
 p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
 repo=ROOT/"source_v49"
 data=ROOT/"public_inputs/jun_data3.xlsx"; partners=repo/"audit_sources/v49/jun_partners.tsv"
 assert hash_file(data)==DATA_SHA and hash_file(partners)==PARTNER_SHA
 seqs,wt,targets,keys,y,_=public_loader(repo)(data,partners)
 assert y.shape==(294,52)
 sys.path.insert(0,str(repo/"src"))
 import v49_ra_sact_reference as v
 replay=json.loads((ROOT/"comparison/jun_frozen_5000.json").read_text())
 Y=y.T.astype(float)
 ext=external_scores(ROOT/"comparison/esmc-300m-torch211/esmc-300m_zero_shot.csv",keys)
 feats={"OHE":features(keys,wt,False,ext),"OHE_PLUS_ESMC":features(keys,wt,True,ext)}
 candidates=[(name,l) for name in feats for l in LAMBDAS]
 metrics={c:np.full(52,np.nan) for c in candidates}
 picks={}
 pred_scores=np.full(52,np.nan)
 for fold in range(6):
   train=[i for i in range(52) if i%6!=fold]; held=[i for i in range(52) if i%6==fold]
   choice,_=v.choose_acst(train,Y)
   validations=[]
   for i in train:
     insrc=[j for j in train if j!=i]
     ctx=v.build_context(Y,insrc)
     base=v.predict_acst(choice,Y,Y[i],ctx)
     validations.append((i,ctx,base))
   inner={}
   for c in candidates:
     x=feats[c[0]]; lam=c[1]
     scores=[]
     for i,ctx,base in validations:
       p=ridge_residual(x,ctx["anchors"],Y[i],base,lam)
       scores.append(v.spearman(Y[i,ctx["eval_idx"]],p[ctx["eval_idx"]]))
     inner[c]=float(np.mean(scores))
   chosen=max(candidates,key=lambda c:inner[c])
   outer=v.build_context(Y,train)
   assert list(outer["anchors"])==replay["folds"][str(fold)]["anchors"]
   for i in held:
     base=v.predict_acst(choice,Y,Y[i],outer)
     pred=ridge_residual(feats[chosen[0]],outer["anchors"],Y[i],base,chosen[1])
     pred_scores[i]=v.spearman(Y[i,outer["eval_idx"]],pred[outer["eval_idx"]])
   picks[str(fold)]={"feature":chosen[0],"lambda":chosen[1],"source_only_best_score":inner[chosen]}
   print("FOLD",fold,"BEST",chosen,"SCORE",float(pred_scores[held].mean()),flush=True)
 assert np.isfinite(pred_scores).all()
 ra=np.array([replay["scores"]["RA_SACT"]["per_context"][t] for t in targets])
 acst=np.array([replay["scores"]["ACST"]["per_context"][t] for t in targets])
 out={"status":"PUBLISHED_OHE_RIDGE_FAMILY_ADAPTATION_COMPLETE",
 "identity":"exploratory adaptation of ProteinNPT paper's one-hot linear ridge and optional unsupervised covariate baseline, NOT actual ProteinNPT architecture",
 "official_source":"OATML-Markslab/ProteinNPT commit ba50f15671870039aff8cff97081073dfcc73eb2",
 "source_only_choice":picks,"target_labels_per_context":12,"num_contexts":52,
 "macro_spearman":float(pred_scores.mean()),"v49_macro_spearman":float(ra.mean()),
 "acst_macro_spearman":float(acst.mean()),"v49_minus_method":bootstrap_diff(ra,pred_scores),
 "method_minus_acst":bootstrap_diff(pred_scores,acst),
 "per_context":dict(zip(targets,map(float,pred_scores))),
 "comparison_caveat":"Custom transfer-based adaptation of a published OHE/ridge baseline family. It is not ProteinNPT official trained model nor an equal pretrained compute comparison. JUN previously inspected; exploratory not prospective.",
 "protected_final_holdout_opened":False}
 a.out.parent.mkdir(exist_ok=True,parents=True)
 a.out.write_text(json.dumps(out,indent=2)+"\n")
 print("RESULT",json.dumps({k:out[k] for k in ("macro_spearman","v49_minus_method","method_minus_acst")}),flush=True)
if __name__=="__main__":main()
