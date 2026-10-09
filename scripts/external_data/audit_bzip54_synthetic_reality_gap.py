#!/usr/bin/env python3
from __future__ import annotations
import argparse, csv, gzip, hashlib, json, math, statistics
from collections import defaultdict
from pathlib import Path

EXPECTED_SHA256 = '1ef699ff6c9e58715eb2e05be367651a6087ba65c9cb9d69c3b30d3887dcd93e'

def sha256(path: Path) -> str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

def num(x: str) -> float:
    try: return float(x)
    except (TypeError,ValueError): return float('nan')

def pearson(pairs):
    xs=[x for x,y in pairs]; ys=[y for x,y in pairs]
    mx=sum(xs)/len(xs); my=sum(ys)/len(ys)
    a=sum((x-mx)*(y-my) for x,y in pairs)
    b=(sum((x-mx)**2 for x in xs)*sum((y-my)**2 for y in ys))**0.5
    return a/b if b else float('nan')

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--table',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    digest=sha256(args.table)
    if digest != EXPECTED_SHA256:
        raise SystemExit(f'unexpected TableS3 hash {digest}')
    with gzip.open(args.table,'rt',encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    by=defaultdict(list); finite=[]
    for r in rows:
        m=num(r.get('logFC','')); pred=num(r.get('Predicted logFC',''))
        name=(r.get('Name') or '').strip(); partner=(r.get('Wt binding partner') or '').strip()
        if math.isfinite(m): by[name].append((partner,m,pred))
        if math.isfinite(m) and math.isfinite(pred): finite.append((pred,m))
    targeted=[]
    for name, vals in sorted(by.items()):
        if '_targeting_' not in name: continue
        target=name.split('_targeting_',1)[0]
        measured=sorted(vals,key=lambda x:x[1],reverse=True)
        predicted=sorted([x for x in vals if math.isfinite(x[2])],key=lambda x:x[2],reverse=True)
        mr=next((i+1 for i,x in enumerate(measured) if x[0]==target),None)
        pr=next((i+1 for i,x in enumerate(predicted) if x[0]==target),None)
        tm=next((x[1] for x in vals if x[0]==target),None)
        tp=next((x[2] for x in vals if x[0]==target and math.isfinite(x[2])),None)
        if mr is None: continue
        best_off=max(x[1] for x in vals if x[0]!=target)
        targeted.append({'name':name,'target':target,'measured_target_rank':mr,
                         'predicted_target_rank':pr,'measured_target_logFC':tm,
                         'predicted_target_logFC':tp,
                         'measured_target_minus_best_offtarget':tm-best_off})
    n=len(targeted)
    def frac(field,k):
        c=sum(r[field] is not None and r[field]<=k for r in targeted)
        return {'count':c,'fraction':c/n}
    margins=[r['measured_target_minus_best_offtarget'] for r in targeted]
    result={
      'schema_version':1,
      'status':'RETROSPECTIVE_EXTERNAL_REALITY_GAP_DIAGNOSTIC',
      'novelty_claim':'NONE',
      'source':{
        'dataset':'GSE306110 TableS3 synthetic bZIP validation',
        'table_sha256':digest,
        'source_code_repo':'gdiss/bZIP',
        'source_code_revision':'7421f522c7efb050d9cd636516c58d1f2ac88f1c',
      },
      'counts':{'rows':len(rows),'all_design_names':len({r.get('Name') for r in rows}),'design_names_with_finite_measurement':len(by),'partner_contexts':len({r.get('Wt binding partner') for r in rows}),
                'targeted_designs_with_measured_intended_target':n,'finite_prediction_measurement_pairs':len(finite)},
      'prediction_measurement_pearson':pearson(finite),
      'intended_target_rank':{
        'measured':{f'top{k}':frac('measured_target_rank',k) for k in (1,3,5,10)},
        'predicted':{f'top{k}':frac('predicted_target_rank',k) for k in (1,3,5,10)},
        'predicted_rank1_but_measured_not_rank1':sum(r['predicted_target_rank']==1 and r['measured_target_rank']!=1 for r in targeted),
        'predicted_top5_but_measured_not_top5':sum(r['predicted_target_rank'] is not None and r['predicted_target_rank']<=5 and r['measured_target_rank']>5 for r in targeted),
      },
      'measured_intended_target_margin':{
        'mean':sum(margins)/n,'median':statistics.median(margins),
        'positive_count':sum(x>0 for x in margins),'positive_fraction':sum(x>0 for x in margins)/n},
      'interpretation':[
        'This is a post-hoc diagnostic on an external study, not a preregistered benchmark.',
        'Predicted intended-target rankings are much more optimistic than measured rankings under this diagnostic.',
        'Generic target-specific bZIP design is prior art; this dataset is evidence for a prediction-to-experiment gap, not novelty for this project.'
      ],
      'per_design':targeted,
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:result[k] for k in ('status','counts','prediction_measurement_pearson','intended_target_rank','measured_intended_target_margin')},sort_keys=True))
if __name__=='__main__': main()
