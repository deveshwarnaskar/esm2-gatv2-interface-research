#!/usr/bin/env python3
from __future__ import annotations
import argparse,csv,hashlib,json,math,random
from collections import defaultdict
from pathlib import Path
import numpy as np, torch
import zipfile, xml.etree.ElementTree as ET, re
from torch import nn

SEED=20261010; AA='ACDEFGHIKLMNPQRSTVWY'; AAIDX={a:i for i,a in enumerate(AA)}
EPOCHS=20; BATCH=32; LR=1e-3; WD=1e-4; BOOT=20000
DATA_SHA='05a1bb524290bd5f9c85c3cb6db6654f831b7207e397feca7fdd2cbf59b7f236'
PARTNER_SHA='681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da'

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def finite(x):
 try:
  v=float(x); return v if math.isfinite(v) else None
 except: return None
def _col_index(ref):
 m=re.match(r'([A-Z]+)',ref or '')
 n=0
 for ch in (m.group(1) if m else 'A'): n=n*26+ord(ch)-64
 return n-1
def iter_xlsx_rows(path):
 ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
 with zipfile.ZipFile(path) as z:
  shared=[]
  if 'xl/sharedStrings.xml' in z.namelist():
   root=ET.fromstring(z.read('xl/sharedStrings.xml'))
   for si in root.findall(ns+'si'):
    shared.append(''.join(t.text or '' for t in si.iter(ns+'t')))
  sheet='xl/worksheets/sheet1.xml'
  with z.open(sheet) as fh:
   for ev,el in ET.iterparse(fh,events=('end',)):
    if el.tag!=ns+'row': continue
    vals={}
    for c in el.findall(ns+'c'):
     ci=_col_index(c.get('r')); typ=c.get('t'); v=c.find(ns+'v')
     raw='' if v is None else (v.text or '')
     if typ=='s': val=shared[int(raw)] if raw else ''
     elif typ=='b': val=(raw=='1')
     elif typ=='inlineStr': val=''.join(t.text or '' for t in c.iter(ns+'t'))
     elif typ=='str': val=raw
     else:
      try: val=float(raw) if raw!='' else None
      except: val=raw
     vals[ci]=val
    if vals:
     out=[None]*(max(vals)+1)
     for i,v in vals.items(): out[i]=v
     yield out
    el.clear()

def load_partner_table(path):
 d={}
 with open(path,encoding='utf-8-sig',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   n=(r.get('Name') or '').strip(); s=(r.get('aa sequence') or '').strip().upper()
   if n and s: d[n]=s
 return d
def load_jun_panels(data3,partner_table):
 if sha(data3)!=DATA_SHA: raise RuntimeError('unexpected JUN workbook hash')
 if sha(partner_table)!=PARTNER_SHA: raise RuntimeError('unexpected JUN partner-table hash')
 seqs=load_partner_table(partner_table); wt=seqs['JUN']; L=len(wt)
 rows=iter(iter_xlsx_rows(data3)); hdr=list(next(rows)); ix={str(x):i for i,x in enumerate(hdr)}
 need={'aa_seq','bZ','STOP','filt','fitness'}
 if need-set(ix): raise RuntimeError(f'missing columns {sorted(need-set(ix))}')
 panels=defaultdict(dict); quantified=set()
 for row in rows:
  if bool(row[ix['filt']]) or bool(row[ix['STOP']]): continue
  t=str(row[ix['bZ']] or '').strip(); enc=str(row[ix['aa_seq']] or '').strip().upper(); y=finite(row[ix['fitness']])
  if not t or t not in seqs or len(enc)<L: continue
  quantified.add(t); jun=enc[:L]
  dif=[(i+1,wt[i],jun[i]) for i in range(L) if wt[i]!=jun[i]]
  if len(dif)!=1 or y is None: continue
  pos,w,m=dif[0]
  if w not in AAIDX or m not in AAIDX or w==m: continue
  k=(pos,w,m)
  if t in panels[k] and panels[k][t]!=y: raise RuntimeError(f'conflict {k} {t}')
  panels[k][t]=y
 targets=sorted(quantified)
 if len(targets)!=52: raise RuntimeError(f'expected 52 targets got {len(targets)}')
 complete=[]
 for k,d in panels.items():
  if all(t in d and math.isfinite(d[t]) for t in targets): complete.append((k,np.array([d[t] for t in targets],np.float32)))
 complete.sort(key=lambda x:x[0])
 if not complete: raise RuntimeError('no complete fitness panels')
 keys=[k for k,_ in complete]; y=np.stack([v for _,v in complete])
 return seqs,wt,targets,keys,y,len(panels)

def _mgs(Q):
 Q=np.asarray(Q,np.float32).copy()
 for j in range(Q.shape[1]):
  v=Q[:,j]
  for k in range(j): v=v-np.dot(Q[:,k],v)*Q[:,k]
  n=float(np.sqrt(np.dot(v,v)))
  if n<1e-12: raise RuntimeError('orthogonal iteration collapsed')
  Q[:,j]=v/n
 return Q
def pca(X,q,seed):
 X=np.asarray(X,np.float32); mu=X.mean(0); Z=X-mu; rg=np.random.default_rng(seed)
 Q=_mgs(rg.standard_normal((Z.shape[1],q)).astype(np.float32))
 for _ in range(20): Q=_mgs(Z.T@(Z@Q))
 for j in range(q):
  k=int(np.argmax(np.abs(Q[:,j])))
  if Q[k,j]<0: Q[:,j]*=-1
 S=Z@Q; sd=S.std(0); sd=np.where(sd<1e-8,1.,sd)
 return (S/sd).astype(np.float32)
def rankdata(x):
 x=np.asarray(x); o=np.argsort(x,kind='mergesort'); r=np.empty(len(x),float); i=0
 while i<len(x):
  j=i+1
  while j<len(x) and x[o[j]]==x[o[i]]: j+=1
  r[o[i:j]]=(i+j-1)/2+1; i=j
 return r
def spear(a,b):
 ra,rb=rankdata(a),rankdata(b)
 if ra.std()==0 or rb.std()==0: return 0.0
 return float(np.corrcoef(ra,rb)[0,1])
def seedall(s): random.seed(s); np.random.seed(s); torch.manual_seed(s)

class Potential(nn.Module):
 def __init__(self):
  super().__init__(); self.ctx=nn.Linear(32,64); self.aa=nn.Embedding(20,16); self.h=nn.Linear(80,32); self.out=nn.Linear(32,1)
 def state(self,x,a):
  z=torch.tanh(self.ctx(x)); return self.out(torch.tanh(self.h(torch.cat([z,self.aa(a)],-1)))).squeeze(-1)
 def delta(self,x,w,m): return self.state(x,m)-self.state(x,w)
class Scalar(nn.Module):
 def __init__(self):
  super().__init__(); self.ctx=nn.Linear(32,64); self.aa=nn.Embedding(20,16); self.h=nn.Linear(96,32); self.out=nn.Linear(32,1)
 def delta(self,x,w,m):
  z=torch.tanh(self.ctx(x)); return self.out(torch.tanh(self.h(torch.cat([z,self.aa(w),self.aa(m)],-1)))).squeeze(-1)
class Hodge(nn.Module):
 def __init__(self):
  super().__init__(); self.ctx=nn.Linear(32,64); self.aa=nn.Embedding(20,16); self.h=nn.Linear(96,32); self.out=nn.Linear(32,1)
 def pair(self,z,a,b):
  return self.out(torch.tanh(self.h(torch.cat([z,self.aa(a),self.aa(b)],-1)))).squeeze(-1)
 def potentials(self,x):
  z=torch.tanh(self.ctx(x)); emb=self.aa.weight; W=self.h.weight; b=self.h.bias
  # Exact factorization of h([z,e_a,e_b]) before tanh: Wz*z + Wa*e_a + Wb*e_b + bias.
  cz=torch.nn.functional.linear(z,W[:,:64],b)
  sa=torch.nn.functional.linear(emb,W[:,64:80],None)
  da=torch.nn.functional.linear(emb,W[:,80:96],None)
  pre=cz[:,None,None,:]+sa[None,:,None,:]+da[None,None,:,:]
  g=self.out(torch.tanh(pre)).squeeze(-1)
  A=.5*(g-g.transpose(1,2))
  return A.transpose(1,2).mean(2)
 def delta(self,x,w,m):
  h=self.potentials(x); return h.gather(1,m[:,None]).squeeze(1)-h.gather(1,w[:,None]).squeeze(1)

def nparams(m): return sum(p.numel() for p in m.parameters())
def make(arm): return Scalar() if arm=='B' else Hodge() if arm=='H' else Potential()

def train(arm,sitefeat,targetfeat,keys,y,train_t,fold):
 seedall(SEED+fold*10+{'A':0,'B':1,'C':2,'H':3}[arm]); model=make(arm); opt=torch.optim.Adam(model.parameters(),lr=LR,weight_decay=WD); mse=nn.MSELoss()
 inds=np.arange(len(keys))
 for ep in range(EPOCHS):
  rg=np.random.default_rng(SEED+fold*100+ep+{'A':0,'B':10,'C':20,'H':30}[arm]); rg.shuffle(inds)
  for st in range(0,len(inds),BATCH):
   bi=inds[st:st+BATCH]; Bn=len(bi); sf=torch.tensor(sitefeat[bi],dtype=torch.float32); tf=torch.tensor(targetfeat[train_t],dtype=torch.float32)
   ctx=torch.cat([sf[:,None,:].expand(-1,len(train_t),-1),tf[None,:,:].expand(Bn,-1,-1)],-1)
   if arm=='A': ctx[:,:,16:]=0
   flat=ctx.reshape(-1,32); w=torch.tensor([AAIDX[keys[i][1]] for i in bi],dtype=torch.long)[:,None].expand(-1,len(train_t)).reshape(-1); m=torch.tensor([AAIDX[keys[i][2]] for i in bi],dtype=torch.long)[:,None].expand(-1,len(train_t)).reshape(-1)
   pred=model.delta(flat,w,m).reshape(Bn,len(train_t)); yy=torch.tensor(y[bi][:,train_t],dtype=torch.float32)
   pc=pred-pred.mean(1,keepdim=True); yc=yy-yy.mean(1,keepdim=True); loss=mse(pc,yc)
   q=torch.softmax(yy,1); loss=loss-(q*torch.log_softmax(pred,1)).sum(1).mean()/math.log(len(train_t))
   opt.zero_grad(set_to_none=True); loss.backward(); opt.step()
 return model

def predict(model,arm,sitefeat,targetfeat,keys,test_t):
 out=[]; model.eval()
 with torch.no_grad():
  for st in range(0,len(keys),64):
   bi=np.arange(st,min(st+64,len(keys))); Bn=len(bi); sf=torch.tensor(sitefeat[bi],dtype=torch.float32); tf=torch.tensor(targetfeat[test_t],dtype=torch.float32)
   ctx=torch.cat([sf[:,None,:].expand(-1,len(test_t),-1),tf[None,:,:].expand(Bn,-1,-1)],-1)
   if arm=='A': ctx[:,:,16:]=0
   flat=ctx.reshape(-1,32); w=torch.tensor([AAIDX[keys[i][1]] for i in bi])[:,None].expand(-1,len(test_t)).reshape(-1); m=torch.tensor([AAIDX[keys[i][2]] for i in bi])[:,None].expand(-1,len(test_t)).reshape(-1)
   out.append(model.delta(flat,w,m).reshape(Bn,len(test_t)).cpu().numpy())
 return np.concatenate(out)
def fold_metrics(y,p,test_t,force_zero=False):
 yy=y[:,test_t]; sp=np.array([0.0 if force_zero else spear(yy[i],p[i]) for i in range(len(y))]); yc=yy-yy.mean(1,keepdims=True); pc=p-p.mean(1,keepdims=True)
 return {'spearman':float(sp.mean()),'centered_rmse':float(np.sqrt(np.mean((yc-pc)**2))),'top1':float(np.mean(np.argmax(yy,1)==np.argmax(p,1)))},sp

def boot(diff):
 diff=np.asarray(diff,float); rg=np.random.default_rng(SEED); vals=np.empty(BOOT)
 for i in range(BOOT): vals[i]=rg.choice(diff,size=len(diff),replace=True).mean()
 q=np.quantile(vals,[.025,.975]); return {'mean':float(diff.mean()),'ci95':[float(q[0]),float(q[1])],'repeats':BOOT,'seed':SEED}

def main():
 ap=argparse.ArgumentParser(); ap.add_argument('--data3',required=True); ap.add_argument('--partner-table',required=True); ap.add_argument('--partner-sequences',required=True); ap.add_argument('--bait-sequences',required=True); ap.add_argument('--bait-embeddings',required=True); ap.add_argument('--partner-embeddings',required=True); ap.add_argument('--output',required=True); a=ap.parse_args(); torch.set_num_threads(4)
 seqs,jun,targets,keys,y,nall=load_jun_panels(a.data3,a.partner_table); print('complete',len(keys),'targets',len(targets),'candidate',nall,flush=True)
 bseq=json.load(open(a.bait_sequences)); pseq=json.load(open(a.partner_sequences));
 if bseq.get('JUN')!=jun: raise RuntimeError('JUN bait sequence mismatch to reused ESM embedding')
 for t in targets:
  if pseq.get(t)!=seqs[t]: raise RuntimeError(f'partner sequence mismatch {t}')
 bp=np.load(a.bait_embeddings,allow_pickle=True); pp=np.load(a.partner_embeddings,allow_pickle=True); bn=[str(x) for x in bp['names']]; pn=[str(x) for x in pp['names']]; bi=bn.index('JUN'); pmap={n:i for i,n in enumerate(pn)}
 residues=np.asarray(bp['residue_embeddings'][bi],np.float32); sites=np.stack([residues[pos-1] for pos,w,m in keys]); sitefeat=pca(sites,16,SEED+1)
 targetraw=np.stack([np.asarray(pp['embeddings'][pmap[t]],np.float32) for t in targets]); targetfeat=pca(targetraw,16,SEED+2)
 folds={i:[] for i in range(6)}
 for j,t in enumerate(targets): folds[j%6].append(j)
 perfold={}; sper={arm:[] for arm in ('A','B','C','H')}; params={}
 for fold in range(6):
  test_t=np.array(folds[fold],int); train_t=np.array([i for i in range(52) if i not in set(test_t)],int); print('fold',fold,'held',len(test_t),flush=True); perfold[str(fold)]={}
  for arm in ('A','B','C','H'):
   model=train(arm,sitefeat,targetfeat,keys,y,train_t,fold); params.setdefault(arm,nparams(model)); pred=predict(model,arm,sitefeat,targetfeat,keys,test_t); met,sp=fold_metrics(y,pred,test_t,force_zero=(arm=='A')); perfold[str(fold)][arm]=met; sper[arm].append(sp); del model
 macro={arm:{k:float(np.mean([perfold[str(f)][arm][k] for f in range(6)])) for k in ('spearman','centered_rmse','top1')} for arm in ('A','B','C','H')}
 # Per-mutation differences averaged across the six independent target folds, then bootstrap mutation panels.
 sm={arm:np.stack(sper[arm],1).mean(1) for arm in sper}; dHC=sm['H']-sm['C']; dHB=sm['H']-sm['B']; dHA=sm['H']-sm['A']; bHC,bHB,bHA=boot(dHC),boot(dHB),boot(dHA)
 fold_wins=sum(perfold[str(f)]['H']['spearman']>perfold[str(f)]['C']['spearman'] for f in range(6))
 checks={'H_beats_C':macro['H']['spearman']>macro['C']['spearman'],'H_C_bootstrap_mean_positive':bHC['mean']>0,'H_within_0p02_of_B':macro['H']['spearman']>=macro['B']['spearman']-.02,'H_A_bootstrap_lower_above_zero':bHA['ci95'][0]>0,'H_beats_C_at_least_4_of_6_folds':fold_wins>=4}; passed=all(checks.values())
 out={'schema_version':1,'status':'V19_HODGE_JUN_GATE_PASS' if passed else 'V19_HODGE_JUN_GATE_FAIL','novelty_claim':'NONE','protected_holdout_opened':False,'sources':{'data3_sha256':sha(a.data3),'partner_table_sha256':sha(a.partner_table)},'config':{'seed':SEED,'epochs':EPOCHS,'batch':BATCH,'lr':LR,'weight_decay':WD,'folds':folds,'loss':'centered MSE + target-choice CE/log(ntrain)','site_pca':16,'partner_pca':16},'candidate_substitutions':nall,'complete_mutations':len(keys),'targets':targets,'parameter_counts':params,'macro':macro,'per_fold':perfold,'bootstrap_H_minus_C':bHC,'bootstrap_H_minus_B':bHB,'bootstrap_H_minus_A':bHA,'folds_H_beats_C':int(fold_wins),'checks':checks,'passed':passed,'decision':'advance Hodge-projected V19 successor to exact full-text/code novelty audit and independent-family confirmation' if passed else 'stop Hodge-projected successor on JUN; preserve direct V19 near-miss and do not retune this endpoint'}
 Path(a.output).parent.mkdir(parents=True,exist_ok=True); Path(a.output).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n'); print(json.dumps({'status':out['status'],'complete_mutations':len(keys),'macro':macro,'params':params,'boot_HC':bHC,'boot_HB':bHB,'boot_HA':bHA,'fold_wins':fold_wins,'checks':checks},sort_keys=True),flush=True)
if __name__=='__main__': main()
