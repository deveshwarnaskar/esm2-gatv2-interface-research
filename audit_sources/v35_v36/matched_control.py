"""Frozen retrospective diagnostic: isolate V36 sequence prior under matched access."""
from __future__ import annotations
import argparse,json
from pathlib import Path
import numpy as np
from audit import module,paired_bootstrap

def choose(candidates,train,Y,D,m):
    ranked=[(m.inner_score(c,train,Y,D),i,c) for i,c in enumerate(candidates)]
    ranked.sort(key=lambda x:(-x[0],x[1]))
    return ranked[0][2],[{'tau':c[0],'beta':c[1],'score':s} for s,_,c in ranked]

def main():
    ap=argparse.ArgumentParser()
    for flag in ('data3','partner-table','published-result','output'):ap.add_argument('--'+flag,required=True)
    args=ap.parse_args();m=module('run_v36_sact_jun')
    seqs,wt,targets,keys,y,nall=m.j.load_jun_panels(args.data3,args.partner_table)
    if len(targets)!=52 or len(keys)!=294 or y.shape!=(294,52):raise RuntimeError('Frozen geometry changed')
    Y=np.asarray(y.T,dtype=np.float64);D=m.sequence_distance_matrix(targets,seqs)
    pub=json.loads(Path(args.published_result).read_text())
    arms={'V36':m.CANDIDATES,'MATCHED_BETA0':[(t,0.) for t in m.TAUS]}
    rows={a:{} for a in arms};selection={a:{} for a in arms};access=[]
    for f in range(6):
        test=[i for i in range(52) if i%6==f];train=[i for i in range(52) if i%6!=f]
        ctx=m.v25.simple_context(Y,train)
        if len(ctx['anchors'])!=12 or len(ctx['eval_idx'])!=282 or set(ctx['anchors'])&set(ctx['eval_idx']):raise RuntimeError('Access violation')
        access.append({'fold':f,'source_partners':[targets[i] for i in train],'held_partners':[targets[i] for i in test],'anchors':list(ctx['anchors']),'eval_idx':ctx['eval_idx'].tolist()})
        for arm,candidates in arms.items():
            c,ranking=choose(candidates,train,Y,D,m)
            selection[arm][str(f)]={'chosen':{'tau':c[0],'beta':c[1]},'ranking':ranking}
            if arm=='V36' and selection[arm][str(f)]['chosen']!=pub['selection'][str(f)]['chosen']:raise RuntimeError('V36 inner selection reproduction failed')
            print(f,arm,c,flush=True)
            for held in test:
                p=m.predict_sact(c,Y,held,ctx,D)
                rows[arm][targets[held]]=m.v.metrics(Y[held,ctx['eval_idx']],p[ctx['eval_idx']])
    macro={a:{q:float(np.mean([rows[a][t][q] for t in targets])) for q in ('spearman','centered_rmse','top10_overlap')} for a in arms}
    err=max(abs(rows['V36'][t][q]-pub['per_target']['SACT'][t][q]) for t in targets for q in rows['V36'][t])
    reproduction=err<1e-12
    a=np.array([rows['V36'][t]['spearman'] for t in targets]);b=np.array([rows['MATCHED_BETA0'][t]['spearman'] for t in targets])
    boot={'V36':paired_bootstrap(a),'V36_minus_MATCHED_BETA0':paired_bootstrap(a-b)}
    wins=int(np.sum(a>b))
    checks={'exact_published_V36_reproduction':reproduction,'positive_V36_lower':boot['V36']['ci95'][0]>0,'matched_increment_lower_above_zero':boot['V36_minus_MATCHED_BETA0']['ci95'][0]>0,'at_least_31_partner_wins':wins>=31,'disjoint_12_282_access':True}
    result={'status':'RETROSPECTIVE_MATCHED_SEQUENCE_INCREMENT_PASS' if all(checks.values()) else 'RETROSPECTIVE_MATCHED_SEQUENCE_INCREMENT_FAIL','prospective_independent_confirmation':False,'outer_V36_results_known_before_freeze':True,'checks':checks,'macro':macro,'bootstrap':boot,'wins':wins,'max_published_V36_prediction_metric_error':err,'selection':selection,'access':access,'per_target':rows,'protected_holdout_opened':False}
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('status','macro','bootstrap','wins','checks')},indent=2))
if __name__=='__main__':main()
