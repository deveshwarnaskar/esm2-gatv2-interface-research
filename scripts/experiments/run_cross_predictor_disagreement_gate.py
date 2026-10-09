#!/usr/bin/env python3
from __future__ import annotations

import argparse, csv, hashlib, json, math
from collections import defaultdict
from pathlib import Path
import numpy as np

FEATURES = ('af3_iptm_avg', 'boltz_iptm_avg', 'colab_iptm_avg')
MIN_TARGET_ROWS = 5
L2 = 1e-2
MAX_STEPS = 5000
LR = 0.05
TOL = 1e-10
BOOTSTRAPS = 20000
BOOTSTRAP_SEED = 20261009


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def parse_float(x: str) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def parse_bool(x: str) -> int | None:
    s = str(x).strip().lower()
    if s in {'true','1','yes','y'}: return 1
    if s in {'false','0','no','n'}: return 0
    return None


def load(path: Path):
    rows=[]
    with path.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            y=parse_bool(r.get('binder',''))
            target=(r.get('target_id') or '').strip()
            vals=[parse_float(r.get(c,'')) for c in FEATURES]
            if y is None or not target or any(v is None for v in vals):
                continue
            vals=np.asarray(vals,dtype=float)
            rows.append({'target':target,'y':y,'af3':vals[0],
                         'mean':float(vals.mean()),'std':float(vals.std(ddof=0))})
    counts=defaultdict(int)
    for r in rows: counts[r['target']]+=1
    allowed={t for t,n in counts.items() if n>=MIN_TARGET_ROWS}
    return [r for r in rows if r['target'] in allowed], dict(sorted(counts.items()))


def fit_logistic(X, y):
    mu=X.mean(0); sd=X.std(0); sd=np.where(sd<1e-12,1.0,sd)
    Z=(X-mu)/sd
    Z=np.concatenate([np.ones((len(Z),1)),Z],axis=1)
    w=np.zeros(Z.shape[1],dtype=float)
    prev=float('inf')
    steps=0
    for step in range(1,MAX_STEPS+1):
        z=np.clip(Z@w,-40,40)
        p=1/(1+np.exp(-z))
        eps=1e-12
        loss=float(-np.mean(y*np.log(p+eps)+(1-y)*np.log(1-p+eps)) + L2*np.sum(w[1:]**2))
        grad=Z.T@(p-y)/len(y)
        grad[1:]+=2*L2*w[1:]
        w-=LR*grad
        steps=step
        if abs(prev-loss)<TOL:
            break
        prev=loss
    return {'w':w,'mu':mu,'sd':sd,'steps':steps,'train_loss':loss}


def predict(model,X):
    Z=(X-model['mu'])/model['sd']
    Z=np.concatenate([np.ones((len(Z),1)),Z],axis=1)
    z=np.clip(Z@model['w'],-40,40)
    return 1/(1+np.exp(-z))


def logloss(y,p):
    p=np.clip(p,1e-9,1-1e-9)
    return float(-np.mean(y*np.log(p)+(1-y)*np.log(1-p)))


def auc(y,p):
    y=np.asarray(y,dtype=int); p=np.asarray(p,dtype=float)
    np1=int(y.sum()); nn=len(y)-np1
    if np1==0 or nn==0: return None
    order=np.argsort(p,kind='mergesort'); ranks=np.empty(len(p),dtype=float)
    i=0
    while i<len(order):
        j=i+1
        while j<len(order) and p[order[j]]==p[order[i]]: j+=1
        ranks[order[i:j]]=(i+1+j)/2.0
        i=j
    return float((ranks[y==1].sum()-np1*(np1+1)/2)/(np1*nn))


def matrix(rows, arm):
    if arm=='A_af3': return np.array([[r['af3']] for r in rows],float)
    if arm=='B_mean': return np.array([[r['mean']] for r in rows],float)
    if arm=='C_mean_disagreement': return np.array([[r['mean'],r['std']] for r in rows],float)
    raise KeyError(arm)


def evaluate_source(rows):
    targets=sorted({r['target'] for r in rows})
    arms=('A_af3','B_mean','C_mean_disagreement')
    out={a:{'targets':{}} for a in arms}
    pooled={a:{'y':[],'p':[]} for a in arms}
    for target in targets:
        train=[r for r in rows if r['target']!=target]
        test=[r for r in rows if r['target']==target]
        ytr=np.array([r['y'] for r in train],float); yte=np.array([r['y'] for r in test],float)
        for arm in arms:
            model=fit_logistic(matrix(train,arm),ytr)
            p=predict(model,matrix(test,arm))
            ll=logloss(yte,p)
            out[arm]['targets'][target]={'n':len(test),'positives':int(yte.sum()),'log_loss':ll,'auc':auc(yte,p),'fit_steps':model['steps']}
            pooled[arm]['y'].extend(yte.tolist()); pooled[arm]['p'].extend(p.tolist())
    for arm in arms:
        vals=[v['log_loss'] for v in out[arm]['targets'].values()]
        y=np.array(pooled[arm]['y']); p=np.array(pooled[arm]['p'])
        out[arm]['target_macro_log_loss']=float(np.mean(vals))
        out[arm]['row_log_loss']=logloss(y,p)
        out[arm]['row_auc']=auc(y,p)
    per_target={t: out['C_mean_disagreement']['targets'][t]['log_loss']-out['B_mean']['targets'][t]['log_loss'] for t in targets}
    return out, per_target


def bootstrap(deltas):
    vals=np.array(list(deltas.values()),float)
    rng=np.random.default_rng(BOOTSTRAP_SEED)
    reps=np.empty(BOOTSTRAPS,float)
    for i in range(BOOTSTRAPS):
        reps[i]=rng.choice(vals,size=len(vals),replace=True).mean()
    lo,hi=np.quantile(reps,[.025,.975])
    return {'observed_mean':float(vals.mean()),'ci95':[float(lo),float(hi)],'target_count':len(vals),'repeats':BOOTSTRAPS,'seed':BOOTSTRAP_SEED}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--bindcraft',type=Path,required=True)
    ap.add_argument('--boltzgen',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    sources={}
    all_deltas={}
    for name,path in [('bindcraft',args.bindcraft),('boltzgen',args.boltzgen)]:
        rows,raw_counts=load(path)
        evals,deltas=evaluate_source(rows)
        sources[name]={'path':str(path),'sha256':sha256(path),'eligible_rows':len(rows),'eligible_targets':len(set(r['target'] for r in rows)),
                       'raw_finite_triple_counts_by_target':raw_counts,'arms':evals,'C_minus_B_per_target':deltas,'C_minus_B_bootstrap':bootstrap(deltas)}
        for t,d in deltas.items(): all_deltas[f'{name}:{t}']=d
    combined=bootstrap(all_deltas)
    bc=sources['bindcraft']['arms']; bg=sources['boltzgen']['arms']
    checks={
      'C_beats_B_bindcraft':bc['C_mean_disagreement']['target_macro_log_loss']<bc['B_mean']['target_macro_log_loss'],
      'C_beats_B_boltzgen':bg['C_mean_disagreement']['target_macro_log_loss']<bg['B_mean']['target_macro_log_loss'],
      'combined_bootstrap_upper_below_zero':combined['ci95'][1]<0,
      'C_not_worse_A_bindcraft':bc['C_mean_disagreement']['target_macro_log_loss']<=bc['A_af3']['target_macro_log_loss'],
      'C_not_worse_A_boltzgen':bg['C_mean_disagreement']['target_macro_log_loss']<=bg['A_af3']['target_macro_log_loss'],
    }
    passed=all(checks.values())
    result={'schema_version':1,'status':'CROSS_PREDICTOR_DISAGREEMENT_GATE_PASS' if passed else 'CROSS_PREDICTOR_DISAGREEMENT_GATE_FAIL',
            'novelty_claim':'NONE','protected_holdout_opened':False,'config':{'features':FEATURES,'min_target_rows':MIN_TARGET_ROWS,'l2':L2,'max_steps':MAX_STEPS,'learning_rate':LR,'tolerance':TOL},
            'sources':sources,'combined_C_minus_B_bootstrap':combined,'checks':checks,'passed':passed,
            'decision':'advance only to exact mechanism/prior-art audit' if passed else 'do not create a disagreement-gated sequence architecture from this evidence'}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    summary={'status':result['status'],'checks':checks,'combined':combined}
    for name in sources:
        a=sources[name]['arms']
        summary[name]={'eligible_rows':sources[name]['eligible_rows'],'eligible_targets':sources[name]['eligible_targets'],
                       'A':a['A_af3']['target_macro_log_loss'],'B':a['B_mean']['target_macro_log_loss'],'C':a['C_mean_disagreement']['target_macro_log_loss'],
                       'C_minus_B':sources[name]['C_minus_B_bootstrap']}
    print(json.dumps(summary,sort_keys=True))

if __name__=='__main__': main()
