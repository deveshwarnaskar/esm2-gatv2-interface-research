#!/usr/bin/env python3
"""Pre-scoring frozen V36-operator stress test on independently pinned SH3 metadata."""
from __future__ import annotations
import argparse,csv,hashlib,importlib.util,json,sys,platform
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
from interface_esm.sequence_anchored_transfer import transfer_landscape

def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
v26=module('exact_sh3_v26',ROOT/'scripts/experiments/run_v26_sh3_matched_onepanel_baselines.py')
v36=module('exact_sh3_v36',ROOT/'audit_sources/v35_v36/experiments/run_v36_sact_jun.py')
m=v26.m
TAUS=(.1,1.,10.,100.)
BETAS=(0.,.5,1.,2.,4.,8.,16.)
FULL=[(t,b) for t in TAUS for b in BETAS]
NOSEQ=[(t,0.) for t in TAUS]
SEQ_ONLY=[(.5,), (1.,), (2.,), (4.,), (8.,), (16.,)]
SEED=20261010
REPEATS=20000
SEQ_SHA='3c2d8f59c9304b1821cd3b67ef7821fd80077ab68d4833531a2f7cff645ba7f3'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def inputs(dms_dir):
    expected=json.loads((HERE/'dms_source_hashes.json').read_text())
    for row in expected:
        p=Path(dms_dir)/row['file']
        if sha(p)!=row['sha256']:raise RuntimeError('DMS source SHA mismatch: '+row['file'])
    if sha(HERE/'partner_sequences.tsv')!=SEQ_SHA:raise RuntimeError('Independent sequence pin mismatch')
    wt,y,counts=m.load_native_myo3_panels(dms_dir)
    if wt!='PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK':raise RuntimeError('Unexpected WT')
    rows=list(csv.DictReader((HERE/'partner_sequences.tsv').open(),delimiter='\t'))
    if [r['gene'] for r in rows]!=m.TARGETS:raise RuntimeError('Partner identities/order changed')
    versions=json.loads((HERE/'sequence_versions.json').read_text())
    for r,entry in zip(rows,versions):
        s=r['sequence']
        if not s or any(a not in m.AAIDX for a in s) or sha_sequence(s)!=entry['sequence_sha256'] or len(s)!=int(r['length']):raise RuntimeError('Invalid partner sequence')
        if entry['organism']['taxonId']!=559292:raise RuntimeError('Wrong species')
    D=np.zeros((8,8),dtype=float)
    for i in range(8):
        for j in range(i+1,8):D[i,j]=D[j,i]=v36.normalized_sequence_distance(rows[i]['sequence'],rows[j]['sequence'])
    Y,layout=v26.flatten_y(y,wt)
    return Y,layout,D,counts

def sha_sequence(s):return hashlib.sha256(s.encode()).hexdigest()

def predict(candidate,Y,held,ctx,D,seq_only=False):
    src=np.asarray(ctx['src'],int)
    if seq_only:
        z=-float(candidate[0])*D[held,src];z-=z.max();w=np.exp(z);w/=w.sum();return w@Y[src]
    tau,beta=candidate
    return transfer_landscape(Y[src],ctx['cal_flat'],Y[held,ctx['cal_flat']],D[held,src],tau=tau,beta=beta)[0]

def score(obs,pred,sites,layout):
    return float(np.mean([m.spearman(obs[layout[p]],pred[layout[p]]) for p in sites]))

def choose(candidates,train,Y,layout,D,seq_only=False):
    ranked=[]
    for order,c in enumerate(candidates):
        vals=[]
        for held in train:
            ctx=v26.build_simple_context(Y,[s for s in train if s!=held],layout)
            pred=predict(c,Y,held,ctx,D,seq_only)
            vals.append(score(Y[held],pred,ctx['eval_sites'],layout))
        ranked.append((float(np.mean(vals)),order,c))
    ranked.sort(key=lambda row:(-row[0],row[1]))
    return ranked[0][2],[{'candidate':list(c),'inner_macro_spearman':s} for s,_,c in ranked]

def bootstrap(values):
    x=np.asarray(values,float)
    if x.shape!=(8,) or not np.isfinite(x).all():raise ValueError('Require eight finite partner means')
    draws=np.random.default_rng(SEED).integers(0,8,size=(REPEATS,8))
    b=x[draws].mean(axis=1)
    return {'mean':float(x.mean()),'ci95':np.quantile(b,[.025,.975]).tolist(),'repeats':REPEATS,'seed':SEED,'unit':'held-out partner'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--dms-dir',required=True);ap.add_argument('--output',required=True);args=ap.parse_args()
    Y,layout,D,counts=inputs(args.dms_dir)
    arms=('SACT_RAW','MATCHED_NO_SEQUENCE','SEQUENCE_ONLY','SIMPLE_SELECTOR','CONSENSUS')
    metrics=('spearman','top1','top3')
    panels={a:{} for a in arms};selection={};access=[]
    for fold in range(4):
        test=[m.TARGETS.index(t) for t in m.FOLDS[fold]];train=[t for t in range(8) if t not in test]
        ctx=v26.build_simple_context(Y,train,layout)
        full,fullrank=choose(FULL,train,Y,layout,D);zero,zerorank=choose(NOSEQ,train,Y,layout,D);seq,seqrank=choose(SEQ_ONLY,train,Y,layout,D,True)
        simple,simplerank=v26.choose_simple(train,Y,layout)
        selection[str(fold)]={'SACT_RAW':{'chosen':list(full),'ranking':fullrank},'MATCHED_NO_SEQUENCE':{'chosen':list(zero),'ranking':zerorank},'SEQUENCE_ONLY':{'chosen':list(seq),'ranking':seqrank},'SIMPLE_SELECTOR':{'chosen':list(simple),'ranking':simplerank}}
        eval_indices=np.concatenate([layout[p] for p in ctx['eval_sites']]).tolist();cal=ctx['cal_flat'].tolist()
        if len(cal)!=19 or len(set(cal))!=19 or len(ctx['eval_sites'])!=52 or set(cal)&set(eval_indices) or set(train)&set(test):raise RuntimeError('Frozen access violation')
        access.append({'fold':fold,'training_partners':[m.TARGETS[t] for t in train],'held_partners':[m.TARGETS[t] for t in test],'excluded_sites_1based':[int(p)+1 for p in ctx['anchors']],'calibration_feature_indices':cal,'evaluation_sites_1based':[p+1 for p in ctx['eval_sites']],'evaluation_feature_indices':eval_indices})
        print('fold',fold,'full',full,'matched',zero,'sequence',seq,'simple',simple,flush=True)
        for held in test:
            preds={'SACT_RAW':predict(full,Y,held,ctx,D),'MATCHED_NO_SEQUENCE':predict(zero,Y,held,ctx,D),'SEQUENCE_ONLY':predict(seq,Y,held,ctx,D,True),'SIMPLE_SELECTOR':v26.predict_simple(simple,Y,Y[held],ctx),'CONSENSUS':ctx['mu']}
            for a,pred in preds.items():
                panels[a][m.TARGETS[held]]={str(p+1):{q:m.panel_metrics(Y[held,layout[p]],v26.v.zscore(pred[layout[p]]))[q] for q in metrics} for p in ctx['eval_sites']}
    partner={a:{t:{q:float(np.mean([row[q] for row in panels[a][t].values()])) for q in metrics} for t in m.TARGETS} for a in arms}
    macro={a:{q:float(np.mean([partner[a][t][q] for t in m.TARGETS])) for q in metrics} for a in arms}
    metric_boot={a:{q:bootstrap([partner[a][t][q] for t in m.TARGETS]) for q in metrics} for a in arms}
    sp={a:np.array([partner[a][t]['spearman'] for t in m.TARGETS]) for a in arms}
    contrasts={b:bootstrap(sp['SACT_RAW']-sp[b]) for b in arms if b!='SACT_RAW'}
    wins={b:int(np.sum(sp['SACT_RAW']>sp[b])) for b in contrasts}
    positive=sum(selection[str(f)]['SACT_RAW']['chosen'][1]>0 for f in range(4))
    reproduction={'simple':abs(macro['SIMPLE_SELECTOR']['spearman']-.7661099865047234)<1e-12,'consensus':abs(macro['CONSENSUS']['spearman']-.7576501349527665)<1e-12}
    checks={'absolute_positive_lower':metric_boot['SACT_RAW']['spearman']['ci95'][0]>0,'superior_to_simple_lower':contrasts['SIMPLE_SELECTOR']['ci95'][0]>0,'at_least_5_of_8_simple_wins':wins['SIMPLE_SELECTOR']>=5,'sequence_selected_in_3_of_4':positive>=3,'matched_sequence_increment_positive_lower':contrasts['MATCHED_NO_SEQUENCE']['ci95'][0]>0,'calibration_increment_positive_lower':contrasts['SEQUENCE_ONLY']['ci95'][0]>0,'baseline_reproduction':all(reproduction.values()),'measured_disjoint_access':True,'source_pins_verified':True}
    result={'status':'EXACT_OPERATOR_SH3_STRESS_TEST_PASS' if all(checks.values()) else 'EXACT_OPERATOR_SH3_STRESS_TEST_FAIL','byte_identical_original_sequence_TSV_replication':'BLOCKED_ORIGINAL_TSV_UNTRACKED','sequence_source':'independently pinned canonical UniProt records; all published partner lengths match','fresh_untouched_confirmation':False,'previous_SH3_family_scores_known':True,'original_JUN_matched_sequence_increment_known':True,'novelty_claim':'NONE','protected_holdout_opened':False,'macro':macro,'metric_bootstrap':metric_boot,'spearman_contrasts':contrasts,'wins':wins,'positive_beta_folds':positive,'baseline_reproduction':reproduction,'checks':checks,'source_row_counts':counts,'sequence_distances':D.tolist(),'selection':selection,'access':access,'per_partner':partner,'per_panel':panels,'runtime':{'python':platform.python_version(),'numpy':np.__version__}}
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('status','macro','spearman_contrasts','wins','checks')},indent=2))
if __name__=='__main__':main()
