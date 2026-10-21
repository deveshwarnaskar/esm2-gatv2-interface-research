#!/usr/bin/env python3
"""JUN matched-mutation test: use ESM-2 partner embeddings for V49 SACT source weighting.

Each outer 6-fold held partner is unseen during source selection. Frozen V49
replay is verified exactly. The NEW candidate swaps source-partner distance
from normalized edit distance to normalized pretrained ESM-2 partner-embedding
cosine distances or their convex mixtures. Source-context leave-one-out
validation alone picks the candidate; no held-out target labels used for
method/hyperparameter selection. This is exploratory, NOT frozen V49.
"""
from __future__ import annotations
import argparse,json,sys,hashlib
from pathlib import Path
import numpy as np

CANDIDATES=('EDIT_FROZEN','ESM2_COS','ESM2_CENTER_COS','MIX50_COS','MIX50_CENTER')
THRESHOLD=.005 # source-only gain required before deviating from frozen V49

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def cosine_distance(X):
    X=np.asarray(X,dtype=float)
    X/=np.maximum(np.linalg.norm(X,axis=1,keepdims=True),1e-12)
    D=1-X@X.T
    D=np.maximum(D,0.)
    np.fill_diagonal(D,0.)
    return D

def normalize_to_edit(src,edit,D):
    a=edit[np.ix_(src,src)]
    b=D[np.ix_(src,src)]
    tr=np.triu_indices(len(src),1)
    le=float(np.median(a[tr]))
    em=float(np.median(b[tr]))
    if em<1e-9: return np.zeros_like(D)
    return D*(le/em)

def main(args):
    root=args.repo.resolve()
    bench=root/'benchmarks/v49_external_plm_20261021'
    sys.path[:0]=[str(root/'src'),str(bench)]
    import v49_ra_sact_reference as v49
    from compare_v49_jun import public_loader,bootstrap_diff,DATA_SHA,PARTNER_SHA
    partner=root/'audit_sources/v49/jun_partners.tsv'
    assert sha(args.workbook)==DATA_SHA and sha(partner)==PARTNER_SHA
    seqs,wt,targets,keys,y,nall=public_loader(root)(args.workbook,partner)
    Y=y.T.astype(float)
    assert Y.shape==(52,294)
    frozen=json.loads((bench/'jun_frozen_5000.json').read_text())
    em=np.load(args.embeddings)
    enames=[str(x) for x in em['names']]
    emb=np.asarray(em['vectors'],dtype=float)
    assert emb.shape==(len(enames),320)
    evmap=dict(zip(enames,emb))
    assert set(targets).issubset(evmap),list(set(targets)-set(evmap))
    E=np.stack([evmap[t] for t in targets])
    edit=np.asarray(v49.sequence_distance_matrix([seqs[t] for t in targets]),dtype=float)
    perf={name:np.full(52,np.nan) for name in CANDIDATES}
    perf['SOURCE_SELECTED']=np.full(52,np.nan)
    fold_reports={}
    for fold in range(6):
        src=[i for i in range(52) if i%6!=fold]
        held=[i for i in range(52) if i%6==fold]
        policy=v49.fit_source_policy(Y[src],[seqs[targets[i]] for i in src],
                                     gate_seed=20261010+fold,gate_permutations=5000)
        assert list(policy.anchors)==frozen['folds'][str(fold)]['anchors']
        assert policy.chosen['family']==frozen['folds'][str(fold)]['selected']['family']
        cen=E-E[src].mean(axis=0,keepdims=True)  # centering uses SOURCE sequences only
        raw=normalize_to_edit(src,edit,cosine_distance(E))
        center=normalize_to_edit(src,edit,cosine_distance(cen))
        matrices={
            'EDIT_FROZEN':edit,
            'ESM2_COS':raw,'ESM2_CENTER_COS':center,
            'MIX50_COS':.5*edit+.5*raw,
            'MIX50_CENTER':.5*edit+.5*center
        }
        # Optimize SACT tau,beta using only outer-source-context LOO labels.
        scoring={}
        sact_choices={}
        for name,D in matrices.items():
            best,ranking=v49.choose_sact(src,Y,D)
            sact_choices[name]=best
            scoring[name]=float(ranking[0]['inner_macro_spearman'])
        # Researcher-fixed guard to avoid accepting tiny source-only gains.
        ordered=sorted(CANDIDATES,key=lambda name:(-scoring[name],CANDIDATES.index(name)))
        best=ordered[0]
        chosen=best if scoring[best]>scoring['EDIT_FROZEN']+THRESHOLD else 'EDIT_FROZEN'
        ctx=v49._policy_context(policy,len(src))
        a=np.asarray(policy.anchors,dtype=int)
        ev=np.asarray(policy.eval_indices,dtype=int)
        for jj in held:
            pred0=v49.predict_unseen_target(policy,Y[src],seqs[targets[jj]],Y[jj,a])
            assert abs(v49.spearman(pred0[ev],Y[jj,ev])-frozen['scores']['RA_SACT']['per_context'][targets[jj]])<1e-10
            tv=v49.target_vector_from_calibration(Y.shape[1],a,Y[jj,a])
            for name,D in matrices.items():
                if name=='EDIT_FROZEN':
                    pred=pred0
                elif policy.chosen['family']=='ACST':
                    pred=pred0
                else:
                    dist=np.asarray(D[jj,src])
                    pred=v49.predict_sact_from_distances(sact_choices[name],Y[src],tv,ctx,dist)
                perf[name][jj]=v49.spearman(pred[ev],Y[jj,ev])
            perf['SOURCE_SELECTED'][jj]=perf[chosen][jj]
        fold_reports[str(fold)]={
            'source_scores':scoring,'source_selected_mode':chosen,
            'best_mode_source_only':best,'source_selected_sact':{n:list(t) for n,t in sact_choices.items()},
            'heldout_contexts':[targets[j] for j in held]
        }
        print('fold',fold,'chosen',chosen,'source scores',scoring,
              'heldout gain',float((perf['SOURCE_SELECTED'][held]-perf['EDIT_FROZEN'][held]).mean()),flush=True)
    a=perf['EDIT_FROZEN']
    report={
        'status':'ESM2_PARTNER_EMBEDDING_V49_EXPLORATORY_COMPLETE',
        'scope':'Replace or mix V49 edit-distance SACT source weighting with official ESM2 partner sequence embeddings; not original GATv2 interface architecture, no de novo designs',
        'embedding_metadata':json.loads(args.embeddings.with_suffix('.json').read_text()),
        'frozen_v49_changed':False,'original_protected_holdout_opened':False,
        'selection':'ESM2 route selected using source-only inner LOO Spearman; predefined +0.005 threshold relative to frozen edit route; original frozen V49 predictions exact',
        'n_contexts':52,'n_mutations':294,'anchors':12,'evaluations':282,
        'metrics':{k:{'macro_spearman':float(v.mean()),
                       **({} if k=='EDIT_FROZEN' else {'delta_vs_v49':bootstrap_diff(v,a,seed=20261022,repeats=10000)})}
                    for k,v in perf.items()},
        'folds':fold_reports,
        'posthoc_exploratory':True
    }
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print(json.dumps(report['metrics'],indent=2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--repo',type=Path,required=True)
    p.add_argument('--workbook',type=Path,required=True)
    p.add_argument('--embeddings',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    main(p.parse_args())
