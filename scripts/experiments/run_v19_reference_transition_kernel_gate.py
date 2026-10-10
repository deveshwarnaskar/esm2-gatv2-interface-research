#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,gzip,hashlib,json,math,random
from pathlib import Path
from collections import defaultdict
import numpy as np, torch
from torch import nn
from interface_esm.reference_transition_kernel import (
    directed_score, mutation_log_odds, reference_conditioned_kernel, zero_diagonal
)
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
class ReferenceKernelModel(nn.Module):
 def __init__(self):
  super().__init__(); self.ctx=nn.Linear(64,16); self.out=nn.Linear(16,400)
 def field(self,x):
  q=self.out(torch.tanh(self.ctx(x))).reshape(-1,20,20)
  return zero_diagonal(q)
 def score(self,x,w,m):
  q=self.field(x); idx=torch.arange(len(x),device=x.device); return q[idx,w,m]
 def sanity(self,x,seed):
  q=self.field(x); n=len(x); g=torch.Generator(device=x.device); g.manual_seed(seed)
  log_p0=torch.randn((n,20),generator=g,device=x.device,dtype=x.dtype)
  w=torch.randint(0,20,(n,),generator=g,device=x.device); m=(w+torch.randint(1,20,(n,),generator=g,device=x.device))%20
  k=reference_conditioned_kernel(log_p0,q); got=mutation_log_odds(k,w,m); ds=directed_score(q,w,m)
  prior=(log_p0.gather(1,m[:,None]).squeeze(1)-log_p0.gather(1,w[:,None]).squeeze(1))
  return float((k.sum(-1)-1).abs().max().detach().cpu()),float(torch.diagonal(q,dim1=-2,dim2=-1).abs().max().detach().cpu()),float((got-(prior+ds)).abs().max().detach().cpu())
def seedall(s): random.seed(s); np.random.seed(s); torch.manual_seed(s)
def centered_mse(pred,yy,mse): return mse(pred-pred.mean(1,keepdim=True),yy-yy.mean(1,keepdim=True))
def target_ce(pred,yy):
 q=torch.softmax(yy,dim=1); return -(q*torch.log_softmax(pred,dim=1)).sum(1).mean()/math.log(54)
def train_model(base_feat,partner_feat,keys,y,train_idx,fold):
 seedall(SEED+fold*10+5); model=ReferenceKernelModel(); opt=torch.optim.Adam(model.parameters(),lr=LR,weight_decay=WD); mse=nn.MSELoss(); inds=np.array(train_idx,int)
 for ep in range(EPOCHS):
  rg=np.random.default_rng(SEED+fold*100+50+ep); rg.shuffle(inds)
  for st in range(0,len(inds),BATCH):
   bi=inds[st:st+BATCH]; bf=torch.tensor(base_feat[bi],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); Bn=len(bi); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(Bn,-1,-1)],-1); flat=ctx.reshape(Bn*54,64); w=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); m=torch.tensor([AAIDX[keys[i][3]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); yy=torch.tensor(y[bi],dtype=torch.float32); pred=model.score(flat,w,m).reshape(Bn,54); loss=centered_mse(pred,yy,mse)+target_ce(pred,yy); opt.zero_grad(set_to_none=True); loss.backward(); opt.step()
 return model
def predict(model,base_feat,partner_feat,keys,idxs):
 model.eval(); outs=[]
 with torch.no_grad():
  for st in range(0,len(idxs),256):
   bi=np.array(idxs[st:st+256],int); bf=torch.tensor(base_feat[bi],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); Bn=len(bi); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(Bn,-1,-1)],-1); flat=ctx.reshape(Bn*54,64); w=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); m=torch.tensor([AAIDX[keys[i][3]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); outs.append(model.score(flat,w,m).reshape(Bn,54).cpu().numpy())
 return np.concatenate(outs,0)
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
 baits=sorted({k[0] for k in keys}); folds={int(k):v for k,v in ref['fold_assignments'].items()}; assert baits==sorted(ref['per_bait']); per={}; sanity_rows=[]; sanity_diag=[]; sanity_identity=[]
 for fold in range(6):
  print(f'fold {fold} start',flush=True); held=set(folds[fold]); tr=[i for i,k in enumerate(keys) if k[0] not in held]; te_by=defaultdict(list)
  for i,k in enumerate(keys):
   if k[0] in held: te_by[k[0]].append(i)
  model=train_model(base_feat,partner_feat,keys,y,tr,fold)
  sample=np.array(tr[:min(128,len(tr))],int); bf=torch.tensor(base_feat[sample],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); ctx=torch.cat([bf,pf[:len(sample)%54] if False else torch.zeros((len(sample),16))],1) if False else None
  # Use 128 actual training contexts paired deterministically with target rows for kernel algebra sanity.
  si=[]
  for j,i in enumerate(sample): si.append(np.concatenate([base_feat[i],partner_feat[j%54]]))
  sx=torch.tensor(np.asarray(si,np.float32)); re,de,ie=model.sanity(sx,SEED+fold); sanity_rows.append(re); sanity_diag.append(de); sanity_identity.append(ie)
  for bait,idxs in sorted(te_by.items()):
   kpred=predict(model,base_feat,partner_feat,keys,idxs); per[bait]={'K':bait_metrics(y,kpred,idxs),'B':ref['per_bait'][bait]['B'],'C':ref['per_bait'][bait]['C']}
 names=['B','C','K']; macro={arm:{m:float(np.mean([per[b][arm][m] for b in per])) for m in ('target_profile_spearman','centered_profile_rmse','top1')} for arm in names}; dKC=[per[b]['K']['target_profile_spearman']-per[b]['C']['target_profile_spearman'] for b in per]; dKB=[per[b]['K']['target_profile_spearman']-per[b]['B']['target_profile_spearman'] for b in per]; bootKC=bootstrap(dKC); bootKB=bootstrap(dKB); frac=float(np.mean(np.asarray(dKC)>0)); checks={'K_at_least_C_plus_0p01':macro['K']['target_profile_spearman']>=macro['C']['target_profile_spearman']+.01,'K_within_0p01_of_B_or_exceeds':macro['K']['target_profile_spearman']>=macro['B']['target_profile_spearman']-.01,'K_minus_C_bootstrap_lower_above_zero':bootKC['ci95'][0]>0,'K_beats_C_at_least_60pct_baits':frac>=.60,'kernel_sanity':max(sanity_rows)<=1e-6 and max(sanity_diag)==0.0 and max(sanity_identity)<=1e-6}; passed=all(checks.values())
 params=sum(p.numel() for p in ReferenceKernelModel().parameters()); out={'schema_version':1,'status':'V19_REFERENCE_CONDITIONED_KERNEL_PASS' if passed else 'V19_REFERENCE_CONDITIONED_KERNEL_FAIL','novelty_claim':'NONE','protected_holdout_opened':False,'source':{'path':a.source_provenance or a.data,'sha256':sha(a.source_provenance or a.data),'cache_path':a.data,'cache_sha256':sha(a.data)},'reference_result':a.reference_result,'config':{'seed':SEED,'epochs':EPOCHS,'batch_panels':BATCH,'lr':LR,'weight_decay':WD,'folds':6,'transition_hidden':16,'trainable_parameters':params,'quantitative_loss':'centered MSE on gauge-fixed q(w->m)','target_choice':'CE/log(54) on same gauge-fixed q(w->m)','design_head':'softmax(log P0 + q(row=current/reference amino acid))'},'candidate_panels_before_completeness':npan,'complete_mutations':M,'baits':len(baits),'partners':54,'fold_assignments':folds,'macro':macro,'bootstrap_K_minus_C':bootKC,'bootstrap_K_minus_B':bootKB,'fraction_baits_K_beats_C':frac,'sanity':{'max_row_sum_error':float(max(sanity_rows)),'max_diagonal_abs':float(max(sanity_diag)),'max_logodds_identity_error':float(max(sanity_identity))},'checks':checks,'passed':passed,'per_bait':per,'decision':'freeze reference-conditioned transition kernel as primary architecture candidate; proceed to exact novelty audit and independent-family confirmation' if passed else 'stop this exact reference-conditioned kernel on bZIP54; preserve result and do not retune'}; Path(a.output).parent.mkdir(parents=True,exist_ok=True); Path(a.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n'); print(json.dumps({'status':out['status'],'params':params,'macro':macro,'boot_KC':bootKC,'boot_KB':bootKB,'fraction_K_beats_C':frac,'sanity':out['sanity'],'checks':checks},sort_keys=True))
if __name__=='__main__': main()
