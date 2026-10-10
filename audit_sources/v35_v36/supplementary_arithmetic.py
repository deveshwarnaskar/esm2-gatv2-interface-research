"""Descriptive uncertainty and independent checks of published V31/V36/V37 rows."""
from pathlib import Path
import json,numpy as np
ROOT=Path(__file__).resolve().parent
OUT=ROOT.parents[1]/'results/independent_v35_v36_audit_20261010'

def boot(x):
    x=np.asarray(x,float);n=len(x)
    if not np.isfinite(x).all():raise ValueError('Nonfinite')
    d=np.random.default_rng(20261010).integers(0,n,size=(20000,n))
    v=x[d].mean(axis=1)
    return {'mean':float(x.mean()),'ci95':np.quantile(v,[.025,.975]).tolist(),'repeats':20000,'seed':20261010,'resampling_unit':'partner'}

def main():
    v31=json.loads((ROOT/'v31_result.json').read_text());v36=json.loads((ROOT/'v36_result.json').read_text());v37=json.loads((ROOT/'v37_result.json').read_text())
    baseline_errors={arm:max(abs(v31['per_target'][arm][t][q]-row[q]) for t,row in v36['per_target'][arm].items() for q in row) for arm in ('ACST','LLRC','CCRC','CONSENSUS')}
    descriptive={a:{q:boot([row[q] for row in rows.values()]) for q in ('spearman','centered_rmse','top10_overlap')} for a,rows in v36['per_target'].items()}
    inner=[]
    for f in range(6):
        r=v36['selection'][str(f)]['inner_ranking'];best0=max((x for x in r if x['beta']==0),key=lambda x:x['inner_macro_spearman'])
        inner.append({'fold':f,'best_matched_beta0_tau':best0['tau'],'full_minus_beta0_inner_spearman':r[0]['inner_macro_spearman']-best0['inner_macro_spearman'],'outer_matched_control_score_available':False})
    targets=list(v37['per_target']['SACT_SH3']);N=len(targets)
    if N!=8 or any(set(rows)!=set(targets) for rows in v37['per_target'].values()):raise ValueError('V37 partner geometry')
    macro={a:{q:float(np.mean([rows[t][q] for t in targets])) for q in ('spearman','top1','top3')} for a,rows in v37['per_target'].items()}
    sp={a:np.array([rows[t]['spearman'] for t in targets]) for a,rows in v37['per_target'].items()}
    b={'SACT_SH3':boot(sp['SACT_SH3'])};wins={}
    for a,x in sp.items():
        if a!='SACT_SH3':b['SACT_SH3_minus_'+a]=boot(sp['SACT_SH3']-x);wins[a]=int(np.sum(sp['SACT_SH3']>x))
    err=max([abs(v-v37['macro'][a][q]) for a,row in macro.items() for q,v in row.items()]+[abs(v-v37['bootstrap'][k]['ci95'][i]) for k,row in b.items() for i,v in enumerate(row['ci95'])])
    folds=sum(v37['sact_selection'][str(f)]['chosen']['beta']>0 for f in range(4))
    numerical_pass=b['SACT_SH3']['ci95'][0]>0 and b['SACT_SH3_minus_SIMPLE_SELECTOR']['ci95'][0]>0 and wins['SIMPLE_SELECTOR']>=5 and folds>=3
    out={'V36_baseline_max_errors_vs_V31':baseline_errors,'V36_descriptive_metric_CIs':descriptive,'V36_inner_sequence_increment':inner,'V37':{'source_commit':'1cc3a94ecb3f055694d632d6bfa7339936d6eb61','published_status':v37['status'],'macro':macro,'bootstrap':b,'wins':wins,'max_difference_from_reported_CIs':float(err),'bootstrap_operator_mismatch':'V37 freeze says partner resampling; implementation resamples sites within each fixed partner. Own CIs resample partners.','wins_match_published':wins==v37['wins'],'positive_beta_folds':folds,'independently_verified_numerical_gate':bool(numerical_pass),'raw_prediction_reproduction':False},'protected_holdout_opened':False,'uncertainty_limit':'Partner bootstrap does not measure cross-family replication or account for all serial development comparisons.'}
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'supplementary_arithmetic.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'V36_baselines_vs_V31':baseline_errors,'V37':out['V37']},indent=2))
if __name__=='__main__':main()
