#!/usr/bin/env python3
from __future__ import annotations
import argparse, importlib.util, json, math
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
P=HERE/'run_v28_kras_acst_replication.py'
spec=importlib.util.spec_from_file_location('v28base',P)
v=importlib.util.module_from_spec(spec); assert spec.loader is not None; spec.loader.exec_module(v)

ASSAYS=('RAF1','PIK3CG','RALGDS','SOS1','DARPin K27','DARPin K55')
SHA='a517f2493f5edf5a70e2f6cfd948461f17a7bf8f1c0d495768a405bcdd5374df'
EXPECTED=352
BUDGET=19
EVAL=333


def load_table5(path:Path):
    if v.sha256(path)!=SHA: raise RuntimeError('Table5 SHA256 mismatch')
    it=iter(v.iter_sheet_rows(path,'TableS5')); header=next(it); col={name:c for c,name in header.items()}
    req={'Pos_real','wt_codon','mt_codon','mean_kcal/mol','id','assay','ddG_conf'}
    if not req<=set(col): raise RuntimeError(f'missing columns {sorted(req-set(col))}')
    maps={a:{} for a in ASSAYS}
    for r in it:
        a=r.get(col['assay'],'')
        if a not in maps or r.get(col['ddG_conf'],'')!='1' or r.get(col['id'],'')=='WT': continue
        pos=r.get(col['Pos_real'],''); wt=r.get(col['wt_codon'],''); mt=r.get(col['mt_codon'],''); val=r.get(col['mean_kcal/mol'],'')
        if pos in ('','NA') or wt in ('','NA') or mt in ('','NA') or val in ('','NA'): continue
        try: key=(int(float(pos)),wt,mt); x=float(val)
        except ValueError: continue
        if not math.isfinite(x): continue
        if key in maps[a]: raise RuntimeError(f'duplicate Table5 mutation {key} in {a}')
        maps[a][key]=x
    common=set.intersection(*(set(maps[a]) for a in ASSAYS)); keys=sorted(common,key=lambda k:(k[0],k[1],k[2]))
    if len(keys)!=EXPECTED: raise RuntimeError(f'expected {EXPECTED} common confident mutations, got {len(keys)}')
    y=np.asarray([[maps[a][k] for k in keys] for a in ASSAYS],float)
    if y.shape!=(6,EXPECTED) or not np.isfinite(y).all(): raise RuntimeError('invalid Table5 matrix')
    pair_equal={}
    for i,a in enumerate(ASSAYS):
        for j in range(i+1,len(ASSAYS)):
            b=ASSAYS[j]; n=int(np.sum(y[i]==y[j])); pair_equal[f'{a}__{b}']=n
            if n!=0: raise RuntimeError(f'partner distinctness invariant failed for {a},{b}: {n} exact matches')
    return keys,y,pair_equal


def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--table5',required=True); ap.add_argument('--output',required=True); args=ap.parse_args()
    path=Path(args.table5); keys,y,pair_equal=load_table5(path)
    A=[]; C=[]; AR=[]; CR=[]; AT=[]; CT=[]; folds={}
    for held in range(6):
        train=[i for i in range(6) if i!=held]; src=y[train]; target=y[held]
        expert,ranking=v.choose_expert(src); cal=v.variance_probes(src,BUDGET); ev=v.complement(EXPECTED,cal)
        if len(cal)!=BUDGET or len(ev)!=EVAL or set(cal.tolist())&set(ev.tolist()): raise RuntimeError('access invariant failed')
        pa=v.predict_profile(src,target[cal],cal,expert); pc=src.mean(axis=0)
        sa=v.spearman(target[ev],pa[ev]); sc=v.spearman(target[ev],pc[ev])
        ra=v.centered_rmse(target[ev],pa[ev]); rc=v.centered_rmse(target[ev],pc[ev])
        ta=v.topk_overlap(target[ev],pa[ev]); tc=v.topk_overlap(target[ev],pc[ev])
        A.append(sa); C.append(sc); AR.append(ra); CR.append(rc); AT.append(ta); CT.append(tc)
        folds[ASSAYS[held]]={'chosen':{'kind':expert.kind,'parameter':expert.parameter},'inner_ranking':ranking,
          'calibration_mutations':[v.key_json(keys[i]) for i in cal],'n_calibration':BUDGET,'n_evaluation':EVAL,
          'ACST':{'spearman':sa,'centered_rmse':ra,'top50_high_value_overlap':ta},
          'CONSENSUS':{'spearman':sc,'centered_rmse':rc,'top50_high_value_overlap':tc}}
    a=np.asarray(A); c=np.asarray(C); d=a-c; rng=np.random.default_rng(v.SEED)
    ba=v.bootstrap(a,rng); bc=v.bootstrap(c,rng); bd=v.bootstrap(d,rng); wins=int(np.sum(a>c))
    passed=bool(ba['ci95'][0]>0 and bd['ci95'][0]>0 and wins>=4)
    out={'schema_version':1,'analysis':'V28 KRAS Table5 high-confidence ACST corrected replication',
      'status':'V28_KRAS_TABLE5_ACST_REPLICATION_PASS' if passed else 'V28_KRAS_TABLE5_ACST_REPLICATION_FAIL','passed':passed,
      'novelty_claim':'NONE','protected_holdout_opened':False,
      'source':{'sha256':SHA,'table':'Weng Supplementary Table 5','value_column':'mean_kcal/mol','filter':'ddG_conf == 1'},
      'cohort':{'partners':list(ASSAYS),'n_partners':6,'n_common_high_confidence_mutations':EXPECTED,'calibration_per_partner':BUDGET,'evaluation_per_partner':EVAL},
      'integrity':{'pair_exact_equal_counts':pair_equal,'all_partner_pairs_zero_exact_matched_values':True},
      'macro':{'ACST':{'spearman':float(a.mean()),'centered_rmse':float(np.mean(AR)),'top50_high_value_overlap':float(np.mean(AT))},
               'CONSENSUS':{'spearman':float(c.mean()),'centered_rmse':float(np.mean(CR)),'top50_high_value_overlap':float(np.mean(CT))},
               'ACST_minus_CONSENSUS_spearman':float(d.mean())},
      'bootstrap':{'ACST':ba,'CONSENSUS':bc,'ACST_minus_CONSENSUS':bd},'targets_ACST_beats_CONSENSUS':wins,
      'criteria':{'ACST_positive_lower_gt_0':bool(ba['ci95'][0]>0),'ACST_minus_CONSENSUS_lower_gt_0':bool(bd['ci95'][0]>0),
        'ACST_beats_consensus_at_least_4_of_6':bool(wins>=4),'exactly_19_calibration_each':True,'exactly_333_evaluation_each':True,
        'zero_calibration_evaluation_overlap':True,'source_cohort_partner_distinctness_invariants':True,'protected_holdout_sealed':True},'folds':folds}
    dest=Path(args.output); dest.parent.mkdir(parents=True,exist_ok=True); dest.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':out['status'],'macro':out['macro'],'bootstrap':out['bootstrap'],'wins':wins,'chosen':{k:x['chosen'] for k,x in folds.items()}},sort_keys=True))

if __name__=='__main__': main()
