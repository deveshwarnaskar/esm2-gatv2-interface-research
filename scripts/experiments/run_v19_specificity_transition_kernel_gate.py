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
class TransitionFieldModel(nn.Module):
 def __init__(self):
  super().__init__(); self.ctx=nn.Linear(64,16); self.out=nn.Linear(16,400)
 def selected(self,x,w,m):
  F=self.out(torch.tanh(self.ctx(x))).reshape(-1,20,20); idx=torch.arange(len(x),device=x.device); row=F[idx,w,:]; raw=row.gather(1,m[:,None]).squeeze(1); logq=torch.log_softmax(row,dim=1); norm=logq.gather(1,m[:,None]).squeeze(1); return raw,norm
def seedall(s): random.seed(s); np.random.seed(s); torch.manual_seed(s)
def centered_mse(pred,yy,mse): return mse(pred-pred.mean(1,keepdim=True),yy-yy.mean(1,keepdim=True))
def target_ce(pred,yy):
 q=torch.softmax(yy,dim=1); return -(q*torch.log_softmax(pred,dim=1)).sum(1).mean()/math.log(54)
def train_model(kind,base_feat,partner_feat,keys,y,train_idx,fold):
 armseed={'A':0,'R':1,'K':1}[kind]; seedall(SEED+fold*10+armseed); model=TransitionFieldModel(); opt=torch.optim.Adam(model.parameters(),lr=LR,weight_decay=WD); mse=nn.MSELoss(); inds=np.array(train_idx,int)
 for ep in range(EPOCHS):
  rg=np.random.default_rng(SEED+fold*100+armseed*10+ep); rg.shuffle(inds)
  for st in range(0,len(inds),BATCH):
   bi=inds[st:st+BATCH]; bf=torch.tensor(base_feat[bi],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); Bn=len(bi); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(Bn,-1,-1)],-1)
   if kind=='A': ctx[:,:,48:]=0
   flat=ctx.reshape(Bn*54,64); w=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); m=torch.tensor([AAIDX[keys[i][3]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); yy=torch.tensor(y[bi],dtype=torch.float32); raw,norm=model.selected(flat,w,m); raw=raw.reshape(Bn,54); norm=norm.reshape(Bn,54); score=raw if kind=='R' else norm; loss=centered_mse(raw,yy,mse)+target_ce(score,yy); opt.zero_grad(set_to_none=True); loss.backward(); opt.step()
 return model
def predict(model,kind,base_feat,partner_feat,keys,idxs):
 model.eval(); ss=[]; rr=[]
 with torch.no_grad():
  for st in range(0,len(idxs),256):
   bi=np.array(idxs[st:st+256],int); bf=torch.tensor(base_feat[bi],dtype=torch.float32); pf=torch.tensor(partner_feat,dtype=torch.float32); Bn=len(bi); ctx=torch.cat([bf[:,None,:].expand(-1,54,-1),pf[None,:,:].expand(Bn,-1,-1)],-1)
   if kind=='A': ctx[:,:,48:]=0
   flat=ctx.reshape(Bn*54,64); w=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); m=torch.tensor([AAIDX[keys[i][3]] for i in bi],dtype=torch.long)[:,None].expand(-1,54).reshape(-1); raw,norm=model.selected(flat,w,m); raw=raw.reshape(Bn,54); norm=norm.reshape(Bn,54); ss.append((raw if kind=='R' else norm).cpu().numpy()); rr.append(raw.cpu().numpy())
 return np.concatenate(ss,0),np.concatenate(rr,0)
def bait_metrics(y,score,raw,idxs,keys):
 yy=y[idxs]; sp=[spear(yy[i],score[i]) for i in range(len(idxs))]; sp=[0.0 if not np.isfinite(x) else x for x in sp]; yyc=yy-yy.mean(1,keepdims=True); rrc=raw-raw.mean(1,keepdims=True); rm=float(np.sqrt(np.mean((rrc-yyc)**2))); top=float(np.mean(np.argmax(score,1)==np.argmax(yy,1)))
 groups=defaultdict(list)
 for local,gi in enumerate(idxs): groups[(keys[gi][1],keys[gi][2])].append(local)
 csp=[]; ng=0
 for locs in groups.values():
  if len(locs)<10: continue
  for t in range(54):
   a=yy[locs,t]; b=raw[locs,t]; r=spear(a,b)
   if np.isfinite(r): csp.append(r); ng+=1
 return {'mutations':len(idxs),'target_profile_spearman':float(np.mean(sp)),'centered_profile_rmse':rm,'target_top1':top,'candidate_profile_spearman':float(np.mean(csp)) if csp else float('nan'),'candidate_groups':ng}
def bootstrap(vals):
 vals=np.asarray(vals,float); rg=np.random.default_rng(SEED); reps=np.empty(BOOT)
 for i in range(BOOT): reps[i]=rg.choice(vals,size=len(vals),replace=True).mean()
 q=np.quantile(reps,[.025,.975]); return {'mean':float(vals.mean()),'ci95':[float(q[0]),float(q[1])],'repeats':BOOT,'seed':SEED}
def invariance_test():
 rg=np.random.default_rng(SEED); x=rg.normal(size=(37,20)); c=rg.normal(size=(37,1)); a=x-np.log(np.exp(x-x.max(1,keepdims=True)).sum(1,keepdims=True))-x.max(1,keepdims=True); z=x+c; b=z-np.log(np.exp(z-z.max(1,keepdims=True)).sum(1,keepdims=True))-z.max(1,keepdims=True); return float(np.max(np.abs(a-b)))
def main():
 ap=argparse.ArgumentParser(); ap.add_argument('--data',required=True); ap.add_argument('--source-provenance',default=None); ap.add_argument('--bait-sequences',required=True); ap.add_argument('--bait-embeddings',required=True); ap.add_argument('--partner-embeddings',required=True); ap.add_argument('--output',required=True); a=ap.parse_args(); torch.set_num_threads(8)
 baitseq=json.load(open(a.bait_sequences)); bp=np.load(a.bait_embeddings,allow_pickle=True); pp=np.load(a.partner_embeddings,allow_pickle=True); bnames=[str(x) for x in bp['names']]; pnames=[str(x) for x in pp['names']]; residue_emb=np.asarray(bp['residue_embeddings'],np.float32); global_emb=np.asarray(bp['global_embeddings'],np.float32); partner_emb=np.asarray(pp['embeddings'],np.float32); keys,y,npan=load_panels(a.data,pnames,baitseq); M=len(keys); print(f'loaded complete_mutations={M} partners={len(pnames)}',flush=True); assert M==4717 and len(pnames)==54
 bmap={n:i for i,n in enumerate(bnames)}; site_all=np.asarray([residue_emb[bmap[b],pos-1] for b,pos,w,m in keys],np.float32); site_z,sm,sc,ssd=pca_fit_transform(site_all,32,SEED+1); bg_zall,bm,bc,bsd=pca_fit_transform(global_emb,16,SEED+2); bgmap={n:bg_zall[i] for i,n in enumerate(bnames)}; bg_z=np.asarray([bgmap[k[0]] for k in keys],np.float32); pg_z,pm,pc,psd=pca_fit_transform(partner_emb,16,SEED+3); base_feat=np.concatenate([site_z,bg_z],1).astype(np.float32); partner_feat=pg_z.astype(np.float32); baits=sorted({k[0] for k in keys}); folds={i:[] for i in range(6)}
 for j,b in enumerate(baits): folds[j%6].append(b)
 per={}
 for fold in range(6):
  print(f'fold {fold} start',flush=True); held=set(folds[fold]); tr=[i for i,k in enumerate(keys) if k[0] not in held]; te_by=defaultdict(list)
  for i,k in enumerate(keys):
   if k[0] in held: te_by[k[0]].append(i)
  models={kind:train_model(kind,base_feat,partner_feat,keys,y,tr,fold) for kind in ('A','R','K')}
  for bait,idxs in sorted(te_by.items()):
   per[bait]={}
   for kind in ('A','R','K'):
    score,raw=predict(models[kind],kind,base_feat,partner_feat,keys,idxs); per[bait][kind]=bait_metrics(y,score,raw,idxs,keys)
    if kind=='A': per[bait][kind]['target_profile_spearman']=0.0
 fields=('target_profile_spearman','centered_profile_rmse','target_top1','candidate_profile_spearman','candidate_groups'); macro={arm:{m:float(np.nanmean([per[b][arm][m] for b in per])) for m in fields} for arm in ('A','R','K')}; dTA=[per[b]['K']['target_profile_spearman']-per[b]['A']['target_profile_spearman'] for b in per]; dCA=[per[b]['K']['candidate_profile_spearman']-per[b]['A']['candidate_profile_spearman'] for b in per]; dCR=[per[b]['K']['candidate_profile_spearman']-per[b]['R']['candidate_profile_spearman'] for b in per]; bootTA=bootstrap(dTA); bootCA=bootstrap(dCA); bootCR=bootstrap(dCR); frac=float(np.mean(np.asarray(dCA)>0)); inv=invariance_test(); accepted_B=0.20391127667519063; accepted_B_rmse=0.8038595958667643
 checks={'K_target_within_0p02_accepted_B':macro['K']['target_profile_spearman']>=accepted_B-.02,'K_target_minus_A_at_least_0p05':macro['K']['target_profile_spearman']-macro['A']['target_profile_spearman']>=.05,'K_target_minus_A_bootstrap_lower_above_zero':bootTA['ci95'][0]>0,'K_candidate_minus_A_at_least_0p02':macro['K']['candidate_profile_spearman']-macro['A']['candidate_profile_spearman']>=.02,'K_candidate_minus_A_bootstrap_lower_above_zero':bootCA['ci95'][0]>0,'K_candidate_beats_raw_control':macro['K']['candidate_profile_spearman']>macro['R']['candidate_profile_spearman'],'K_candidate_beats_A_at_least_70pct_baits':frac>=.70,'K_rmse_no_worse_than_accepted_B':macro['K']['centered_profile_rmse']<=accepted_B_rmse,'row_constant_invariance':inv<=1e-6}; passed=all(checks.values()); params=sum(p.numel() for p in TransitionFieldModel().parameters()); out={'schema_version':1,'status':'V19_SPECIFICITY_TRANSITION_KERNEL_PASS' if passed else 'V19_SPECIFICITY_TRANSITION_KERNEL_FAIL','novelty_claim':'NONE','protected_holdout_opened':False,'source':{'path':a.source_provenance or a.data,'sha256':sha(a.source_provenance or a.data),'cache_path':a.data,'cache_sha256':sha(a.data)},'config':{'seed':SEED,'epochs':EPOCHS,'batch_panels':BATCH,'lr':LR,'weight_decay':WD,'folds':6,'transition_hidden':16,'trainable_parameters':params,'normalized_target_evidence':'log softmax over 20 candidate residues','raw_control_same_initialization':True,'candidate_group_min_mutants':10},'candidate_panels_before_completeness':npan,'complete_mutations':M,'baits':len(baits),'partners':54,'fold_assignments':folds,'macro':macro,'bootstrap_K_target_minus_A':bootTA,'bootstrap_K_candidate_minus_A':bootCA,'bootstrap_K_candidate_minus_raw':bootCR,'fraction_baits_K_candidate_beats_A':frac,'row_constant_invariance_max_error':inv,'checks':checks,'passed':passed,'per_bait':per,'decision':'primary conditional architecture candidate; proceed to independent-family confirmation and full novelty audit' if passed else 'stop this exact transition-kernel realization on bZIP54; preserve result'}; Path(a.output).parent.mkdir(parents=True,exist_ok=True); Path(a.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n'); print(json.dumps({'status':out['status'],'params':params,'macro':macro,'boot_target_A':bootTA,'boot_candidate_A':bootCA,'boot_candidate_R':bootCR,'fraction_candidate_A':frac,'invariance':inv,'checks':checks},sort_keys=True))
if __name__=='__main__': main()
