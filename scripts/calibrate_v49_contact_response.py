"""Fixed post-fit calibration audit; all raw negative results preserved."""
import json
from pathlib import Path
import numpy as np
from interface_esm.v49_contact_response import calibrate_response_residual
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import load_jun_panels,DATA_SHA,PARTNER_SHA,sha
from evaluate_matched_fos_internal import calc_metrics
root=Path(__file__).resolve().parents[1];out=root/'results/v49_contact_response_20261022'
r=json.loads((out/'results.json').read_text());assert r['status']=='COMPLETE'
d=json.loads((out/'prepared_source_evidence.json').read_text())
import argparse
p=argparse.ArgumentParser();p.add_argument('--workbook',type=Path,required=True);args=p.parse_args()
assert sha(args.workbook)==DATA_SHA
seqs,wt,names,keys,y,_=load_jun_panels(args.workbook,root/'audit_sources/v49/jun_partners.tsv')
Y=y.T
result=dict(status='COMPLETE',scope='fixed post-fit inference safeguard on reused development contexts; raw model failures preserved',
 rule='nonnegative residual slope bounded to [0,1], ridge strength equal to anchor count; no outer-outcome tuning',
 original_final_holdout_scored=False,contexts={},macro={})
for name,c in r['contexts'].items():
 e=d['contexts'][name];base=np.asarray(e['prediction'])
 a=e['policy']['anchors'];cal=e['calibration'];ev=np.asarray(e['policy']['eval_indices'])
 rows=[];control=None
 for run in c['runs']:
  pred,control,meta=calibrate_response_residual(base,run['prediction'],a,cal,d['source_scale'])
  rows.append(dict(arm=run['arm'],seed=run['seed'],calibration=meta,
    metrics=calc_metrics(pred,Y[names.index(name)],ev),prediction=pred.tolist()))
 result['contexts'][name]=dict(V49=calc_metrics(base,Y[names.index(name)],ev),
   V49_calibration_only=calc_metrics(control,Y[names.index(name)],ev),runs=rows)
for arm in ['V49','V49_calibration_only']:
 result['macro'][arm]={m:float(np.mean([c[arm][m] for c in result['contexts'].values()])) for m in ['spearman','mae','precision_at_10']}
for arm in r['config']['arms']:
 runs=[x for c in result['contexts'].values() for x in c['runs'] if x['arm']==arm]
 result['macro'][arm]={m:float(np.mean([x['metrics'][m] for x in runs])) for m in ['spearman','mae','precision_at_10']}
 result['macro'][arm]['alphas']=[x['calibration']['alpha'] for x in runs]
(out/'calibrated_results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result['macro'],indent=2))
