#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,gzip,hashlib,json,math
from pathlib import Path
from collections import defaultdict
import numpy as np
SEED=20261010; Q=8; RIDGE=1.0; BOOT=20000; AA=set('ACDEFGHIKLMNPQRSTVWY')
def sha(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def num(x):
 try:
  v=float(x); return v if math.isfinite(v) else None
 except: return None
def truth(x): return str(x).strip().upper()=='TRUE'
def qc(r):
 vals=[num(r.get(k)) for k in ('i1','i2','i3','o1','o2','o3')]
 return all(v is not None for v in vals) and all(v>10 for v in vals[:3]) and all(v>0 for v in vals[3:]) and truth(r.get('expected_bait')) and (r.get('wt_bait') or '').strip()!='ATF7'
def read_data(path,names):
 pidx={n:i for i,n in enumerate(names)}; wt={}
 # pass 1: source-QC WT predictions
 with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   try: nm=int(r.get('Nmut_bait') or -1)
   except: continue
   if nm!=0 or not qc(r): continue
   bait=(r.get('wt_bait') or '').strip(); partner=(r.get('wt_prey') or '').strip(); pred=num(r.get('ind_model_pred'))
   if bait and partner in pidx and pred is not None: wt[(bait,partner)]=pred
 panels={}
 # pass 2: canonical single substitutions
 with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   try: nm=int(r.get('Nmut_bait') or -1)
   except: continue
   if nm!=1 or not qc(r): continue
   bait=(r.get('wt_bait') or '').strip(); partner=(r.get('wt_prey') or '').strip(); pos=(r.get('pos_bait') or '').strip(); w=(r.get('wt_aa_bait') or '').strip(); m=(r.get('mut_aa_bait') or '').strip()
   if partner not in pidx or len(w)!=1 or len(m)!=1 or w not in AA or m not in AA or w==m: continue
   y=num(r.get('dLFC')); pm=num(r.get('ind_model_pred')); pw=wt.get((bait,partner))
   if y is None or pm is None or pw is None: continue
   key=(bait,pos,w,m)
   if key not in panels: panels[key]=np.full((len(names),2),np.nan,dtype=np.float32)
   panels[key][pidx[partner]]=(y,pm-pw)
 complete=[(k,v) for k,v in panels.items() if np.isfinite(v).all()]
 complete.sort(key=lambda kv:kv[0])
 keys=[k for k,v in complete]; y=np.stack([v[:,0] for k,v in complete]).astype(np.float64); base=np.stack([v[:,1] for k,v in complete]).astype(np.float64)
 return keys,y,base,len(wt),len(panels)
def rankdata(x):
 order=np.argsort(x,kind='mergesort'); ranks=np.empty(len(x),float); i=0
 while i<len(x):
  j=i+1
  while j<len(x) and x[order[j]]==x[order[i]]: j+=1
  ranks[order[i:j]]=(i+j-1)/2+1; i=j
 return ranks
def spearman(a,b):
 ra=rankdata(np.asarray(a)); rb=rankdata(np.asarray(b)); sa=ra.std(); sb=rb.std()
 return None if sa==0 or sb==0 else float(np.corrcoef(ra,rb)[0,1])
def metrics(y,p):
 e=p-y; return {'rmse':float(np.sqrt(np.mean(e*e))),'mae':float(np.mean(np.abs(e))),'spearman':spearman(y,p)}
def fold_coords(emb,held):
 tr=np.array([i for i in range(len(emb)) if i!=held]); X=emb[tr]; mu=X.mean(0); Z=X-mu; u,s,vt=np.linalg.svd(Z,full_matrices=False); comp=vt[:Q].T; A=Z@comp; sd=A.std(0); sd=np.where(sd<1e-8,1.0,sd); A=A/sd; x=((emb[held]-mu)@comp)/sd; return tr,A,x
def main():
 ap=argparse.ArgumentParser(); ap.add_argument('--data',required=True); ap.add_argument('--embeddings',required=True); ap.add_argument('--output',required=True); a=ap.parse_args()
 npz=np.load(a.embeddings,allow_pickle=True); names=[str(x) for x in npz['names']]; emb=np.asarray(npz['embeddings'],float)
 keys,y,base,nwt,npan=read_data(a.data,names); M,T=y.shape
 if T!=54 or M<100: raise RuntimeError(f'unexpected complete matrix {M}x{T}')
 E=y-base; rng=np.random.default_rng(SEED); per={}; preds={arm:np.empty_like(y) for arm in ('A','B','C','D')}
 for held,name in enumerate(names):
  tr,X,x=fold_coords(emb,held); et=E[:,tr]; mu=et.mean(1); ec=et-mu[:,None]; inv=np.linalg.inv(X.T@X+RIDGE*np.eye(Q)); W=ec@X@inv; pr=W@x
  rr=np.random.default_rng(SEED+held); perm=rr.permutation(len(tr)); Xs=X[perm]; invs=np.linalg.inv(Xs.T@Xs+RIDGE*np.eye(Q)); Ws=ec@Xs@invs; prs=Ws@x
  pa=base[:,held]; pb=pa+mu; pc=pb+pr; pd=pb+prs
  for arm,p in zip(('A','B','C','D'),(pa,pb,pc,pd)): preds[arm][:,held]=p
  per[name]={'n_mutations':M,'A':metrics(y[:,held],pa),'B':metrics(y[:,held],pb),'C':metrics(y[:,held],pc),'D':metrics(y[:,held],pd)}
 macro={}
 for arm in ('A','B','C','D'):
  macro[arm]={k:float(np.mean([per[n][arm][k] for n in names if per[n][arm][k] is not None])) for k in ('rmse','mae','spearman')}
 deltas=np.array([per[n]['C']['rmse']-per[n]['B']['rmse'] for n in names]); br=np.random.default_rng(SEED); reps=np.empty(BOOT)
 for i in range(BOOT): reps[i]=br.choice(deltas,size=T,replace=True).mean()
 ci=np.quantile(reps,[.025,.975]); frac=float(np.mean(deltas<0)); gainC=macro['B']['rmse']-macro['C']['rmse']; gainD=macro['B']['rmse']-macro['D']['rmse']; rel=gainC/macro['B']['rmse']
 checks={'C_beats_B_macro':gainC>0,'relative_rmse_gain_at_least_1pct':rel>=.01,'bootstrap_upper_below_zero':float(ci[1])<0,'C_beats_B_at_least_60pct_partners':frac>=.60,'shuffled_gain_less_than_half_C_gain':gainD < .5*gainC}
 passed=all(checks.values())
 out={'schema_version':1,'status':'V19_EXPERIMENTAL_RESIDUAL_GATE_PASS' if passed else 'V19_EXPERIMENTAL_RESIDUAL_GATE_FAIL','novelty_claim':'NONE','protected_holdout_opened':False,'source':{'path':a.data,'sha256':sha(a.data)},'embeddings':{'path':a.embeddings,'sha256':sha(a.embeddings),'model':'esm2_t6_8M_UR50D','layer':6},'config':{'seed':SEED,'pca_components':Q,'ridge_lambda':RIDGE,'bootstraps':BOOT,'split':'leave-one-partner-out','baseline':'ind_model_pred mutant minus same-bait/same-partner WT'},'source_qc_wt_pairs':nwt,'candidate_mutation_panels_before_completeness':npan,'complete_mutations':M,'partners':T,'partner_names':names,'macro':macro,'C_minus_B_partner_rmse':{n:float(per[n]['C']['rmse']-per[n]['B']['rmse']) for n in names},'bootstrap':{'observed_mean':float(deltas.mean()),'ci95':[float(ci[0]),float(ci[1])],'repeats':BOOT,'seed':SEED},'fraction_partners_C_beats_B':frac,'relative_rmse_gain_C_over_B':float(rel),'absolute_rmse_gain_C_over_B':float(gainC),'absolute_rmse_gain_D_over_B':float(gainD),'checks':checks,'passed':passed,'per_partner':per,'decision':'advance to architecture implementation and deeper exact-mechanism audit' if passed else 'do not promote this experimental-residual realization; preserve V19 kernel separately'}
 Path(a.output).parent.mkdir(parents=True,exist_ok=True); Path(a.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'status':out['status'],'complete_mutations':M,'A':macro['A'],'B':macro['B'],'C':macro['C'],'D':macro['D'],'relative_gain':rel,'bootstrap':out['bootstrap'],'fraction_C_beats_B':frac,'checks':checks},sort_keys=True))
if __name__=='__main__': main()
