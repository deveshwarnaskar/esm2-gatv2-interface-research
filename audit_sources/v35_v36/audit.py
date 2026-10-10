"""Independent arithmetic and operator audit; never loads protected holdouts."""
from __future__ import annotations
import argparse, importlib.util, json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent

def module(name):
    p=ROOT/'experiments'/f'{name}.py'
    spec=importlib.util.spec_from_file_location(name,p)
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

def paired_bootstrap(values):
    x=np.asarray(values,dtype=float)
    if x.shape!=(52,) or not np.isfinite(x).all():raise ValueError('Expected 52 finite partners')
    draws=np.random.default_rng(20261010).integers(0,52,size=(20000,52))
    b=x[draws].mean(axis=1)
    return {'mean':float(x.mean()),'ci95':np.quantile(b,[.025,.975]).tolist(),'repeats':20000,'seed':20261010}

def arithmetic(result):
    targets=sorted(result['per_target']['SACT'])
    if len(targets)!=52:raise ValueError('Partner count')
    macro={};scores={}
    for arm,rows in result['per_target'].items():
        if sorted(rows)!=targets:raise ValueError('Mismatched partner identities')
        macro[arm]={q:float(np.mean([rows[t][q] for t in targets])) for q in ('spearman','centered_rmse','top10_overlap')}
        scores[arm]=np.array([rows[t]['spearman'] for t in targets])
    boot={'SACT':paired_bootstrap(scores['SACT'])}
    wins={}
    for arm in scores:
        if arm=='SACT':continue
        boot['SACT_minus_'+arm]=paired_bootstrap(scores['SACT']-scores[arm])
        wins[arm]=int(np.sum(scores['SACT']>scores[arm]))
    errors=[abs(v-result['macro'][arm][q]) for arm,row in macro.items() for q,v in row.items()]
    errors.extend(abs(v-result['bootstrap'][k]['ci95'][i]) for k,row in boot.items() for i,v in enumerate(row['ci95']))
    errors.extend(abs(row['mean']-result['bootstrap'][k]['mean']) for k,row in boot.items())
    beta_folds=sum(result['selection'][str(f)]['chosen']['beta']>0 for f in range(6))
    choices_valid=True
    for f in range(6):
        ranking=result['selection'][str(f)]['inner_ranking']
        if len(ranking)!=28:raise ValueError('Inner grid count')
        best=max(x['inner_macro_spearman'] for x in ranking)
        choice=result['selection'][str(f)]['chosen']
        found=[x for x in ranking if (x['tau'],x['beta'])==(choice['tau'],choice['beta'])]
        choices_valid &= bool(len(found)==1 and found[0]['inner_macro_spearman']==best)
    return {'macro':macro,'bootstrap':boot,'wins':wins,'max_published_arithmetic_error':float(max(errors)),
            'wins_match_published':wins==result['targets_SACT_beats'],
            'inner_choices_maximize_published_scores':choices_valid,'positive_beta_folds':beta_folds,
            'independently_verified_numerical_gate':boot['SACT']['ci95'][0]>0 and boot['SACT_minus_ACST']['ci95'][0]>0 and wins['ACST']>=31 and beta_folds>=4,
            'raw_prediction_reproduction':False,'raw_source_integrity_verified':False,
            'calibration_disjointness_on_actual_data_verified':False,
            'limitation':'Recomputed from published per-partner metrics, not raw assay predictions; source/workflow hardcoded checks are not independent evidence.'}

def operator_counterexample():
    m=module('run_v36_sact_jun')
    Y=np.array([[1.,2.,0.],[11.,12.,10.],[1.,2.,999.]])
    ctx={'src':np.array([0,1]),'anchors':(0,1),'eval_idx':np.array([2]),'mu':Y[:2].mean(axis=0)}
    old=m.v25.predict_simple(('SOFTMAX',1.),Y,Y[2],ctx)
    new=m.predict_sact((1.,0.),Y,2,ctx,np.zeros((3,3)))
    return {'V25_query_prediction':float(old[2]),'V36_beta0_query_prediction':float(new[2]),'difference':float(abs(old[2]-new[2])),
            'V25_strength_grid':[.1,1.,10.,100.],'V36_effective_strength_grid':sorted(1./np.asarray(m.TAUS)),
            'beta0_exact_V25_equivalence':False,'sequence_attribution':'UNRESOLVED_WITHOUT_MATCHED_BETA0_OUTER_CONTROL'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--published-result',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
    r=json.loads(Path(args.published_result).read_text())
    out={'source_commit':'28b1d113ed1989dbabc53855cc1093c802fd6e46','published_status':r['status'],
         'arithmetic':arithmetic(r),'operator':operator_counterexample(),'protected_holdout_opened':False}
    Path(args.output).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'numerical_gate':out['arithmetic']['independently_verified_numerical_gate'],'max_arithmetic_error':out['arithmetic']['max_published_arithmetic_error'],'operator':out['operator']},indent=2))
if __name__=='__main__':main()
