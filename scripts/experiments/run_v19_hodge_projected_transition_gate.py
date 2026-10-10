#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,gzip,hashlib,json,math,random
from pathlib import Path
from collections import defaultdict
import numpy as np, torch
from torch import nn
SEED=20261010; AA='ACDEFGHIKLMNPQRSTVWY'; AAIDX={a:i for i,a in enumerate(AA)}; EPOCHS=8; BATCH=64; LR=1e-3; WD=1e-4; BOOT=20000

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
def load_panels(path,partners,baitseq):
 pidx={n:i for i,n in enumerate(partners)}; panels={}; compact=str(path).endswith('.tsv')
 opener=(lambda p: open(p,'rt',encoding='utf-8-sig',newline='')) if compact else (lambda p: gzip.open(p,'rt',encoding='utf-8-sig',newline=''))
 with opener(path) as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if not compact:
    try: nm=int(r.get('Nmut_bait') or -1)
    except: continue
    if nm!=1 or not qc(r): continue
   bait=(r.get('wt_bait') or '').strip(); partner=(r.get('wt_prey') or '').strip(); pos=(r.get('pos_bait') or '').strip(); w=(r.get('wt_aa_bait') or '').strip(); m=(r.get('mut_aa_bait') or '').strip(); y=num(r.get('dLFC'))
   if bait not in baitseq or partner not in pidx or y is None or len(w)!=1 or len(m)!=1 or w not in AAIDX or m not in AAIDX or w==m: continue
   try: pi=int(pos)
   except: continue
   if not (1<=pi<=len(baitseq[bait])) or baitseq[bait][pi-1]!=w: continue
   key=(bait,pi,w,m)
   if key not in panels: panels[key]=np.full(len(partners),np.nan,dtype=np.float32)
   panels[key][pidx[partner]]=y
 complete=[(k,v) for k,v in panels.items() if np.isfinite(v).all()]; complete.sort(key=lambda kv:kv[0])
 keys=[k for k,v in complete]; y=np.stack([v for k,v in complete]).astype(np.float32)
 return keys,y,len(panels)
def _mgs(Q):
 Q=np.asarray(Q,np.float32).copy()
 for j in range(Q.shape[1]):
  v=Q[:,j]
  for k in range(j): v=v-np.dot(Q[:,k],v)*Q[:,k]
  n=float(np.sqrt(np.dot(v,v)))
  if n<1e-12: raise RuntimeError("orthogonal iteration collapsed")
  Q[:,j]=v/n
 return Q
def pca_fit_transform(X,q,seed):
 X=np.asarray(X,np.float32); mu=X.mean(0); Z=X-mu
 rg=np.random.default_rng(seed); Q=_mgs(rg.standard_normal((Z.shape[1],q)).astype(np.float32))
 # Outcome-free orthogonal iteration approximating leading right singular vectors.
 for _ in range(20):
  Y=Z.T@(Z@Q)
  Q=_mgs(Y)
 comp=Q
 for j in range(comp.shape[1]):
  k=int(np.argmax(np.abs(comp[:,j])))
  if comp[k,j]<0: comp[:,j]*=-1
 S=Z@comp; sd=S.std(0); sd=np.where(sd<1e-8,1.,sd)
 return (S/sd).astype(np.float32),mu,comp,sd
def pca_apply(X,mu,comp,sd): return (((np.asarray(X,np.float32)-mu)@comp)/sd).astype(np.float32)
def rankdata(x):
 x=np.asarray(x); order=np.argsort(x,kind='mergesort'); ranks=np.empty(len(x),float); i=0
 while i<len(x):
  j=i+1
  while j<len(x) and x[order[j]]==x[order[i]]: j+=1
  ranks[order[i:j]]=(i+j-1)/2+1; i=j
 return ranks
def spear(a,b):
 ra,rb=rankdata(a),rankdata(b)
 if ra.std()==0 or rb.std()==0:return np.nan
 return float(np.corrcoef(ra,rb)[0,1])
class ProjectedTransitionModel(nn.Module):
 def __init__(self):
  super().__init__(); self.ctx=nn.Linear(64,16); self.out=nn.Linear(16,400)
 def components(self,x,w,m):
  F=self.out(torch.tanh(self.ctx(x))).reshape(-1,20,20); A=0.5*(F-F.transpose(1,2)); rho=A.sum(2); E=-rho/20.0; G=E[:,None,:]-E[:,:,None]; idx=torch.arange(len(x),device=x.device); raw=F[idx,w,m]; grad=G[idx,w,m]; return grad,raw
 def diagnostics(self,x):
  F=self.out(torch.tanh(self.ctx(x))).reshape(-1,20,20); A=0.5*(F-F.transpose(1,2)); rho=A.sum(2); E=-rho/20.0; G=E[:,None,:]-E[:,:,None]; R=A-G; return float(E.mean(1).abs().max().detach().cpu()),float(R.sum(2).abs().max().detach().cpu())
def seedall(s): random.seed(s); np.random.seed(s); torch.manual_seed(s)
def centered_mse(pred,yy,mse): return mse(pred-pred.mean(1,keepdim=True),yy-yy.mean(1,keepdim=True))
def target_ce(pred,yy):
 q=torch.softmax(yy,dim=1); return -(q*torch.log_softmax(pred,dim=1)).sum(1).mean()/math.log(54)
def train_model(base_feat,partner_feat,keys,y,train_idx,fold):
 seedall(SEED+fold*10+4); model=ProjectedTransitionModel(); opt=torch.optim.Adam(model.parameters(),lr=LR,weight_decay=WD); mse=nn.MSELoss(); inds=np.array(train_idx,int)
 for ep in range(EPOCHS):
  rg=np.random.default_rng(SEED+fold*100+40+ep); rg.shuffle(inds)
  for st in range(0,len(inds),BATCH):
   bi=inds[st:st+BATCH]; bf=torch.tensor(base_feat[bi],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); Bn=len(bi); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(Bn,-1,-1)],-1); flat=ctx.reshape(Bn*54,64); w=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); m=torch.tensor([AAIDX[keys[i][3]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); yy=torch.tensor(y[bi],dtype=torch.float32); grad,raw=model.components(flat,w,m); grad=grad.reshape(Bn,54); raw=raw.reshape(Bn,54); loss=centered_mse(raw,yy,mse)+target_ce(grad,yy); opt.zero_grad(set_to_none=True); loss.backward(); opt.step()
 return model
def predict(model,base_feat,partner_feat,keys,idxs):
 model.eval(); gs=[]; raws=[]
 with torch.no_grad():
  for st in range(0,len(idxs),256):
   bi=np.array(idxs[st:st+256],int); bf=torch.tensor(base_feat[bi],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); Bn=len(bi); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(Bn,-1,-1)],-1); flat=ctx.reshape(Bn*54,64); w=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); m=torch.tensor([AAIDX[keys[i][3]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); g,r=model.components(flat,w,m); gs.append(g.reshape(Bn,54).cpu().numpy()); raws.append(r.reshape(Bn,54).cpu().numpy())
 return np.concatenate(gs,0),np.concatenate(raws,0)
def bait_metrics(y,p,idxs):
 yy=y[idxs]; pp=p; sp=[spear(yy[i],pp[i]) for i in range(len(idxs))]; sp=[0.0 if not np.isfinite(x) else x for x in sp]; yyc=yy-yy.mean(1,keepdims=True); ppc=pp-pp.mean(1,keepdims=True); rm=float(np.sqrt(np.mean((ppc-yyc)**2))); top=float(np.mean(np.argmax(pp,1)==np.argmax(yy,1))); return {'mutations':len(idxs),'target_profile_spearman':float(np.mean(sp)),'centered_profile_rmse':rm,'top1':top}
def bootstrap(vals):
 vals=np.asarray(vals,float); rg=np.random.default_rng(SEED); reps=np.empty(BOOT)
 for i in range(BOOT): reps[i]=rg.choice(vals,size=len(vals),replace=True).mean()
 q=np.quantile(reps,[.025,.975]); return {'mean':float(vals.mean()),'ci95':[float(q[0]),float(q[1])],'repeats':BOOT,'seed':SEED}
def main():
 ap=argparse.ArgumentParser(); ap.add_argument('--data',required=True); ap.add_argument('--source-provenance',default=None); ap.add_argument('--bait-sequences',required=True); ap.add_argument('--bait-embeddings',required=True); ap.add_argument('--partner-embeddings',required=True); ap.add_argument('--reference-result',required=True); ap.add_argument('--output',required=True); a=ap.parse_args(); torch.set_num_threads(8)
 baitseq=json.load(open(a.bait_sequences)); bp=np.load(a.bait_embeddings,allow_pickle=True); pp=np.load(a.partner_embeddings,allow_pickle=True); ref=json.load(open(a.reference_result)); bnames=[str(x) for x in bp['names']]; pnames=[str(x) for x in pp['names']]; residue_emb=np.asarray(bp['residue_embeddings'],np.float32); global_emb=np.asarray(bp['global_embeddings'],np.float32); partner_emb=np.asarray(pp['embeddings'],np.float32); keys,y,npan=load_panels(a.data,pnames,baitseq); M=len(keys); print(f'loaded complete_mutations={M} partners={len(pnames)}',flush=True); assert M==4717 and len(pnames)==54
 bmap={n:i for i,n in enumerate(bnames)}; site_all=np.asarray([residue_emb[bmap[b],pos-1] for b,pos,w,m in keys],np.float32); site_z,sm,sc,ssd=pca_fit_transform(site_all,32,SEED+1); bg_zall,bm,bc,bsd=pca_fit_transform(global_emb,16,SEED+2); bgmap={n:bg_zall[i] for i,n in enumerate(bnames)}; bg_z=np.asarray([bgmap[k[0]] for k in keys],np.float32); pg_z,pm,pc,psd=pca_fit_transform(partner_emb,16,SEED+3); base_feat=np.concatenate([site_z,bg_z],1).astype(np.float32); partner_feat=pg_z.astype(np.float32)
 baits=sorted({k[0] for k in keys}); folds={int(k):v for k,v in ref['fold_assignments'].items()}; assert baits==sorted(ref['per_bait']); per={}; diag_mean=[]; diag_div=[]
 for fold in range(6):
  print(f'fold {fold} start',flush=True); held=set(folds[fold]); tr=[i for i,k in enumerate(keys) if k[0] not in held]; te_by=defaultdict(list)
  for i,k in enumerate(keys):
   if k[0] in held: te_by[k[0]].append(i)
  model=train_model(base_feat,partner_feat,keys,y,tr,fold)
  sample_idx=np.array(tr[:min(2,len(tr))],int); bf=torch.tensor(base_feat[sample_idx],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(len(sample_idx),-1,-1)],-1).reshape(-1,64)
  with torch.no_grad(): dm,dd=model.diagnostics(ctx); diag_mean.append(dm); diag_div.append(dd)
  for bait,idxs in sorted(te_by.items()):
   g,r=predict(model,base_feat,partner_feat,keys,idxs); per[bait]={'P_state':bait_metrics(y,g,idxs),'P_total':bait_metrics(y,r,idxs),'A':ref['per_bait'][bait]['A'],'B':ref['per_bait'][bait]['B'],'C':ref['per_bait'][bait]['C']}
 names=['A','B','C','P_state','P_total']; macro={arm:{m:float(np.mean([per[b][arm][m] for b in per])) for m in ('target_profile_spearman','centered_profile_rmse','top1')} for arm in names}; dPA=[per[b]['P_state']['target_profile_spearman']-per[b]['A']['target_profile_spearman'] for b in per]; dPB=[per[b]['P_state']['target_profile_spearman']-per[b]['B']['target_profile_spearman'] for b in per]; dPC=[per[b]['P_state']['target_profile_spearman']-per[b]['C']['target_profile_spearman'] for b in per]; bootPA=bootstrap(dPA); bootPB=bootstrap(dPB); bootPC=bootstrap(dPC); frac=float(np.mean(np.asarray(dPA)>0)); accepted_C=0.18216243323007505; accepted_B_rmse=0.8038595958667643; checks={'P_state_minus_A_at_least_0p05':macro['P_state']['target_profile_spearman']-macro['A']['target_profile_spearman']>=.05,'P_state_minus_A_bootstrap_lower_above_zero':bootPA['ci95'][0]>0,'P_state_within_0p02_of_scalar_B':macro['P_state']['target_profile_spearman']>=macro['B']['target_profile_spearman']-.02,'P_state_exceeds_accepted_C':macro['P_state']['target_profile_spearman']>accepted_C,'P_total_rmse_no_worse_than_accepted_B':macro['P_total']['centered_profile_rmse']<=accepted_B_rmse,'P_state_beats_A_at_least_70pct_baits':frac>=.70,'hodge_diagnostics':max(diag_mean)<1e-5 and max(diag_div)<1e-5}; passed=all(checks.values())
 model_params=sum(p.numel() for p in ProjectedTransitionModel().parameters()); out={'schema_version':1,'status':'V19_HODGE_PROJECTED_TRANSITION_PASS' if passed else 'V19_HODGE_PROJECTED_TRANSITION_FAIL','novelty_claim':'NONE','protected_holdout_opened':False,'source':{'path':a.source_provenance or a.data,'sha256':sha(a.source_provenance or a.data),'cache_path':a.data,'cache_sha256':sha(a.data)},'reference_result':a.reference_result,'config':{'seed':SEED,'epochs':EPOCHS,'batch_panels':BATCH,'lr':LR,'weight_decay':WD,'folds':6,'transition_hidden':16,'trainable_parameters':model_params,'target_choice':'Hodge gradient P_state only','quantitative_loss':'centered MSE on raw P_total','hodge_projection':'antisymmetric raw field -> complete-graph least-squares gradient potential'},'candidate_panels_before_completeness':npan,'complete_mutations':M,'baits':len(baits),'partners':54,'fold_assignments':folds,'macro':macro,'bootstrap_Pstate_minus_A':bootPA,'bootstrap_Pstate_minus_B':bootPB,'bootstrap_Pstate_minus_C':bootPC,'fraction_baits_Pstate_beats_A':frac,'max_abs_state_mean':float(max(diag_mean)),'max_abs_residual_divergence':float(max(diag_div)),'checks':checks,'passed':passed,'per_bait':per,'decision':'primary conditional architecture candidate; proceed to independent-family confirmation and full novelty audit' if passed else 'stop this exact projected-transition successor on bZIP54; preserve result'}; Path(a.output).parent.mkdir(parents=True,exist_ok=True); Path(a.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n'); print(json.dumps({'status':out['status'],'params':model_params,'macro':macro,'boot_PA':bootPA,'boot_PB':bootPB,'boot_PC':bootPC,'fraction_PA':frac,'diag_mean':max(diag_mean),'diag_div':max(diag_div),'checks':checks},sort_keys=True))
if __name__=='__main__': main()
