#!/usr/bin/env python3
from __future__ import annotations

import argparse, csv, hashlib, json, math, random
from collections import Counter
from pathlib import Path
import numpy as np
import torch
from torch import nn

torch.set_num_threads(1)

SEED=20261009
MIN_TEAM_ROWS=20
STEPS=2000
LR=1e-2
WEIGHT_DECAY=1e-3
BOOTSTRAPS=20000
AA20='ACDEFGHIKLMNPQRSTVWY'
HYDRO=set('AVILMFWY')
AROM=set('FWY')


def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()


def pbool(x):
    s=str(x).strip().lower()
    if s in {'true','1','yes'}: return 1
    if s in {'false','0','no'}: return 0
    return None


def features(seq: str) -> list[float]:
    s=''.join(a for a in str(seq).strip().upper() if a in AA20)
    n=max(len(s),1); c=Counter(s)
    f=[c[a]/n for a in AA20]
    f += [len(s)/100.0,
          (c['K']+c['E'])/n,
          (c['D']+c['E'])/n,
          (c['K']+c['R'])/n,
          sum(c[a] for a in HYDRO)/n,
          sum(c[a] for a in AROM)/n,
          c['G']/n,c['P']/n,c['C']/n]
    return f


def load(path: Path):
    rows=[]
    with path.open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            team=(r.get('team') or '').strip(); seq=(r.get('sequence') or '').strip()
            det=pbool(r.get('leah_12k_detected','')); up=pbool(r.get('leah_12k_isup',''))
            if not team or not seq or det is None or up is None: continue
            rows.append({'team':team,'x':features(seq),'det':det,'up':up})
    counts=Counter(r['team'] for r in rows)
    allowed={t for t,n in counts.items() if n>=MIN_TEAM_ROWS}
    return [r for r in rows if r['team'] in allowed], dict(sorted(counts.items()))


def seed_all(seed=SEED):
    random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)


def standardize(train_x, test_x):
    mu=train_x.mean(0); sd=train_x.std(0,unbiased=False); sd=torch.where(sd<1e-8,torch.ones_like(sd),sd)
    return (train_x-mu)/sd,(test_x-mu)/sd


class LinearFinal(nn.Module):
    def __init__(self,d):
        super().__init__(); self.out=nn.Linear(d,1)
    def forward(self,x): return self.out(x).squeeze(-1)


class CapacityFinal(nn.Module):
    def __init__(self,d):
        super().__init__(); self.h=nn.Linear(d,2); self.out=nn.Linear(2,1)
    def forward(self,x): return self.out(torch.tanh(self.h(x))).squeeze(-1)


class Sequential(nn.Module):
    def __init__(self,d):
        super().__init__(); self.detect=nn.Linear(d,1); self.conditional=nn.Linear(d,1)
    def logits(self,x): return self.detect(x).squeeze(-1),self.conditional(x).squeeze(-1)
    def final_prob(self,x):
        d,u=self.logits(x); return torch.sigmoid(d)*torch.sigmoid(u)


def train_direct(model,x,y):
    seed_all(); opt=torch.optim.Adam(model.parameters(),lr=LR,weight_decay=WEIGHT_DECAY); bce=nn.BCEWithLogitsLoss()
    for _ in range(STEPS):
        opt.zero_grad(set_to_none=True); loss=bce(model(x),y); loss.backward(); opt.step()
    return model


def train_seq(model,x,det,up):
    seed_all(); opt=torch.optim.Adam(model.parameters(),lr=LR,weight_decay=WEIGHT_DECAY); bce=nn.BCEWithLogitsLoss(); mask=det>0.5
    if not bool(mask.any()): raise RuntimeError('no detected rows in training fold')
    for _ in range(STEPS):
        opt.zero_grad(set_to_none=True); ld,lu=model.logits(x); loss=bce(ld,det)+bce(lu[mask],up[mask]); loss.backward(); opt.step()
    return model


def logloss(y,p):
    p=np.clip(np.asarray(p,float),1e-9,1-1e-9); y=np.asarray(y,float)
    return float(-np.mean(y*np.log(p)+(1-y)*np.log(1-p)))


def auc(y,p):
    y=np.asarray(y,int); p=np.asarray(p,float); n1=int(y.sum()); n0=len(y)-n1
    if n1==0 or n0==0: return None
    order=np.argsort(p,kind='mergesort'); ranks=np.empty(len(p),float); i=0
    while i<len(order):
        j=i+1
        while j<len(order) and p[order[j]]==p[order[i]]: j+=1
        ranks[order[i:j]]=(i+1+j)/2.0; i=j
    return float((ranks[y==1].sum()-n1*(n1+1)/2)/(n1*n0))


def bootstrap(deltas):
    vals=np.asarray(list(deltas.values()),float); rng=np.random.default_rng(SEED); reps=np.empty(BOOTSTRAPS,float)
    for i in range(BOOTSTRAPS): reps[i]=rng.choice(vals,size=len(vals),replace=True).mean()
    lo,hi=np.quantile(reps,[.025,.975])
    return {'observed_mean':float(vals.mean()),'ci95':[float(lo),float(hi)],'team_count':len(vals),'repeats':BOOTSTRAPS,'seed':SEED}


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--data',type=Path,required=True); ap.add_argument('--output',type=Path,required=True); args=ap.parse_args()
    rows,raw_counts=load(args.data); teams=sorted({r['team'] for r in rows}); d=len(rows[0]['x'])
    arms={a:{'teams':{},'all_y':[],'all_p':[]} for a in ['A_direct_linear','B_direct_capacity','C_sequential_survival']}
    for team in teams:
        tr=[r for r in rows if r['team']!=team]; te=[r for r in rows if r['team']==team]
        xtr=torch.tensor(np.asarray([r['x'] for r in tr]),dtype=torch.float32); xte=torch.tensor(np.asarray([r['x'] for r in te]),dtype=torch.float32)
        xtr,xte=standardize(xtr,xte)
        ytr=torch.tensor([r['up'] for r in tr],dtype=torch.float32); yte=np.asarray([r['up'] for r in te],float)
        dtr=torch.tensor([r['det'] for r in tr],dtype=torch.float32); utr=torch.tensor([r['up'] for r in tr],dtype=torch.float32)
        seed_all(); A=train_direct(LinearFinal(d),xtr,ytr)
        seed_all(); B=train_direct(CapacityFinal(d),xtr,ytr)
        seed_all(); C=train_seq(Sequential(d),xtr,dtr,utr)
        with torch.no_grad():
            pred={'A_direct_linear':torch.sigmoid(A(xte)).numpy(),
                  'B_direct_capacity':torch.sigmoid(B(xte)).numpy(),
                  'C_sequential_survival':C.final_prob(xte).numpy()}
        for arm,p in pred.items():
            arms[arm]['teams'][team]={'n':len(te),'positives':int(yte.sum()),'log_loss':logloss(yte,p),'auc':auc(yte,p)}
            arms[arm]['all_y']+=yte.tolist(); arms[arm]['all_p']+=p.tolist()
    for arm in arms:
        vals=[v['log_loss'] for v in arms[arm]['teams'].values()]
        arms[arm]['team_macro_log_loss']=float(np.mean(vals)); arms[arm]['row_log_loss']=logloss(arms[arm]['all_y'],arms[arm]['all_p']); arms[arm]['row_auc']=auc(arms[arm]['all_y'],arms[arm]['all_p'])
        del arms[arm]['all_y']; del arms[arm]['all_p']
    deltas={t:arms['C_sequential_survival']['teams'][t]['log_loss']-arms['B_direct_capacity']['teams'][t]['log_loss'] for t in teams}
    boot=bootstrap(deltas); frac=float(np.mean([x<0 for x in deltas.values()]))
    checks={'C_beats_B_macro':arms['C_sequential_survival']['team_macro_log_loss']<arms['B_direct_capacity']['team_macro_log_loss'],
            'bootstrap_upper_below_zero':boot['ci95'][1]<0,
            'C_beats_A_macro':arms['C_sequential_survival']['team_macro_log_loss']<arms['A_direct_linear']['team_macro_log_loss'],
            'at_least_60pct_teams_improve':frac>=0.60}
    passed=all(checks.values())
    result={'schema_version':1,'status':'SEQUENTIAL_EXPERIMENTAL_SURVIVAL_GATE_PASS' if passed else 'SEQUENTIAL_EXPERIMENTAL_SURVIVAL_GATE_FAIL',
            'novelty_claim':'NONE','protected_holdout_opened':False,'source':{'path':str(args.data),'sha256':sha256(args.data)},
            'config':{'seed':SEED,'min_team_rows':MIN_TEAM_ROWS,'steps':STEPS,'learning_rate':LR,'weight_decay':WEIGHT_DECAY,'feature_dim':d},
            'eligible_rows':len(rows),'eligible_teams':len(teams),'raw_counts_by_team':raw_counts,'arms':arms,'C_minus_B_per_team':deltas,'C_minus_B_bootstrap':boot,
            'fraction_teams_C_beats_B':frac,'checks':checks,'passed':passed,
            'decision':'advance only to exact mechanism/prior-art audit and independent-target confirmation' if passed else 'do not build a sequential-survival inverse-folding architecture from this evidence'}
    args.output.parent.mkdir(parents=True,exist_ok=True); args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':result['status'],'eligible_rows':len(rows),'teams':len(teams),'A':arms['A_direct_linear']['team_macro_log_loss'],'B':arms['B_direct_capacity']['team_macro_log_loss'],'C':arms['C_sequential_survival']['team_macro_log_loss'],'bootstrap':boot,'fraction_teams_C_beats_B':frac,'checks':checks},sort_keys=True))

if __name__=='__main__': main()
