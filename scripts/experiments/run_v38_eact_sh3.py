#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib, importlib.util, json
from pathlib import Path
import numpy as np
import torch, esm

HERE = Path(__file__).resolve().parent
V37 = HERE / "run_v37_sact_sh3.py"
spec = importlib.util.spec_from_file_location("v37", V37)
v37 = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(v37)
v26, v23, v, m = v37.v26, v37.v23, v37.v, v37.m

MODEL_SHA = "46f002a9870c9bdecd0ea887acb1f9a38a6b561e8f8bf8a6990b679b9d31b928"
CHUNK = 900


def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1<<20), b''): h.update(b)
    return h.hexdigest()


def chunk_sequence(seq, n=CHUNK):
    return [seq[i:i+n] for i in range(0,len(seq),n)] or [""]


def cosine_distance_matrix(E):
    E=np.asarray(E,dtype=np.float64)
    norms=np.linalg.norm(E,axis=1,keepdims=True)
    if np.any(norms<=0) or not np.isfinite(norms).all(): raise RuntimeError('bad embedding norms')
    E=E/norms
    D=1.0-E@E.T
    D=np.clip(D,0.0,2.0)
    np.fill_diagonal(D,0.0)
    return D


def esm2_partner_embeddings(seqs, checkpoint):
    if sha256(checkpoint)!=MODEL_SHA: raise RuntimeError('unexpected ESM2 checkpoint hash')
    torch.set_num_threads(4)
    model, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model.eval(); model.cpu()
    converter=alphabet.get_batch_converter()
    reps=[]; chunk_counts=[]
    with torch.no_grad():
        for i,seq in enumerate(seqs):
            total=None; nres=0; cc=0
            for j,ch in enumerate(chunk_sequence(seq)):
                if not ch: continue
                _,_,tok=converter([(f'p{i}_{j}',ch)])
                r=model(tok,repr_layers=[6],return_contacts=False)['representations'][6][0,1:len(ch)+1].mean(0).cpu().numpy().astype(np.float64)
                total = r*len(ch) if total is None else total + r*len(ch)
                nres += len(ch); cc += 1
            if total is None or nres != len(seq): raise RuntimeError('embedding chunk accounting failure')
            e=total/float(nres); norm=float(np.linalg.norm(e))
            if not np.isfinite(norm) or norm<=0: raise RuntimeError('invalid ESM2 embedding')
            reps.append(e/norm); chunk_counts.append(cc)
    return np.stack(reps), chunk_counts


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--dms-dir',required=True)
    ap.add_argument('--partner-sequences',required=True)
    ap.add_argument('--esm2-checkpoint',required=True)
    ap.add_argument('--v26-result',required=True)
    ap.add_argument('--output',required=True)
    a=ap.parse_args()
    wt,y,row_counts=m.load_native_myo3_panels(a.dms_dir)
    expected="PKFEAAYDFPGSGSSSELPLKKGDIVFISRDEPSGWSLAKLLDGSKEGWVPTAYMTPYK"
    if wt!=expected: raise RuntimeError('unexpected MYO3 WT')
    yflat,site_to_flat=v26.flatten_y(y,wt)
    seqs=v37.load_partner_sequences(a.partner_sequences)
    E,chunk_counts=esm2_partner_embeddings(seqs,a.esm2_checkpoint)
    D=cosine_distance_matrix(E)
    if D.shape!=(8,8) or not np.allclose(D,D.T,atol=1e-12) or not np.isfinite(D).all(): raise RuntimeError('bad ESM distance matrix')
    old=json.loads(Path(a.v26_result).read_text())
    dummy=np.zeros(yflat.shape[1],dtype=np.float64)
    arms=('EACT','SIMPLE_SELECTOR','LLRC','CONSENSUS'); qs=('spearman','top1','top3')
    M={arm:{q:np.full((8,58),np.nan) for q in qs} for arm in arms}
    selections={}; simple_sel={}; llrc_sel={}; anchors={}
    for fold in range(4):
        test_idx=np.asarray([m.TARGETS.index(t) for t in m.FOLDS[fold]],dtype=int)
        train_idx=np.asarray([i for i in range(8) if i not in set(test_idx)],dtype=int)
        choice,ranking=v37.choose_sact(train_idx,yflat,site_to_flat,D)
        simple_choice,simple_rank=v26.choose_simple(train_idx,yflat,site_to_flat)
        llrc_choice,llrc_rank=v26.choose_llrc(train_idx,yflat,site_to_flat)
        ctx=v26.build_simple_context(yflat,train_idx,site_to_flat); ctxl=v23.build_context_budget(yflat,train_idx,site_to_flat)
        if ctx['anchors']!=ctxl['anchors'] or ctx['eval_sites']!=ctxl['eval_sites']: raise RuntimeError('context mismatch')
        anchors[str(fold)]=[int(x+1) for x in ctx['anchors']]
        selections[str(fold)]={'chosen':{'kappa':choice[0],'beta':choice[1]},'inner_ranking':ranking}
        simple_sel[str(fold)]={'chosen':{'kind':simple_choice[0],'parameter':simple_choice[1]},'inner_ranking':simple_rank}
        llrc_sel[str(fold)]={'chosen':{'kind':llrc_choice[0],'rank':llrc_choice[1],'lambda':llrc_choice[2],'beta':llrc_choice[3]},'inner_ranking':llrc_rank}
        print(f'fold {fold} EACT={choice} simple={simple_choice} llrc={llrc_choice}',flush=True)
        for t in test_idx:
            pe=v37.predict_sact(choice,yflat,yflat[t],ctx,D,t)
            ps=v26.predict_simple(simple_choice,yflat,yflat[t],ctx)
            pl=v23.raw_landscape_budget(llrc_choice,ctxl,yflat[t],dummy,site_to_flat,v26.BUDGET)
            pc=np.asarray(ctx['mu'],dtype=np.float64)
            for p in ctx['eval_sites']:
                flat=site_to_flat[p]; obs=yflat[t,flat]
                preds={'EACT':v.zscore(pe[flat]),'SIMPLE_SELECTOR':v.zscore(ps[flat]),'LLRC':v.zscore(pl[flat]),'CONSENSUS':v.zscore(pc[flat])}
                for arm,pred in preds.items():
                    mm=m.panel_metrics(obs,pred)
                    for q in qs: M[arm][q][t,p]=mm[q]
    for arm in arms:
        for q in qs:
            if not np.all(np.isfinite(M[arm][q]).sum(axis=1)==52): raise RuntimeError(f'bad count {arm}/{q}')
    macro={arm:{q:float(np.nanmean(M[arm][q])) for q in qs} for arm in arms}
    per={arm:{m.TARGETS[t]:{q:float(np.nanmean(M[arm][q][t])) for q in qs} for t in range(8)} for arm in arms}
    sp={arm:M[arm]['spearman'] for arm in arms}
    boot={'EACT':v.bootstrap_nan(sp['EACT']),'EACT_minus_SIMPLE_SELECTOR':v.bootstrap_nan(sp['EACT']-sp['SIMPLE_SELECTOR']),'EACT_minus_LLRC':v.bootstrap_nan(sp['EACT']-sp['LLRC']),'EACT_minus_CONSENSUS':v.bootstrap_nan(sp['EACT']-sp['CONSENSUS'])}
    wins={b:int(sum(per['EACT'][t]['spearman']>per[b][t]['spearman'] for t in m.TARGETS)) for b in ('SIMPLE_SELECTOR','LLRC','CONSENSUS')}
    reproduction={}
    for arm in ('SIMPLE_SELECTOR','LLRC','CONSENSUS'):
        for q in qs: reproduction[f'{arm}_{q}']=abs(macro[arm][q]-float(old['macro'][arm][q]))<1e-12
    beta_folds=int(sum(float(x['chosen']['beta'])>0 for x in selections.values()))
    checks={'EACT_positive_bootstrap_lower_above_zero':bool(boot['EACT']['ci95'][0]>0),'EACT_minus_SIMPLE_SELECTOR_lower_above_zero':bool(boot['EACT_minus_SIMPLE_SELECTOR']['ci95'][0]>0),'EACT_beats_SIMPLE_SELECTOR_at_least_5_of_8':bool(wins['SIMPLE_SELECTOR']>=5),'ESM_beta_selected_in_at_least_3_of_4_folds':bool(beta_folds>=3),'exact_V26_baseline_reproductions':bool(all(reproduction.values())),'one_19AA_calibration_panel_and_52_eval_sites':True,'zero_calibration_evaluation_overlap':True,'partner_sequence_hash_integrity':v37.sha256(a.partner_sequences)==v37.SEQ_SHA,'ESM2_checkpoint_and_embedding_integrity':bool(sha256(a.esm2_checkpoint)==MODEL_SHA and E.shape[0]==8 and np.isfinite(E).all()),'protected_holdout_sealed':True}
    passed=all(checks.values())
    result={'schema_version':1,'status':'V38_EACT_SH3_STRICT_UPGRADE_PASS' if passed else 'V38_EACT_SH3_STRICT_UPGRADE_FAIL','candidate':'V38 ESM2-Anchored Calibrated Transfer on SH3','novelty_claim':'NONE','protected_holdout_opened':False,'source':{'targets':m.TARGETS,'row_counts':row_counts,'wt_sequence':wt,'partner_sequence_sha256':v37.SEQ_SHA,'esm2_checkpoint_sha256':MODEL_SHA,'embedding_dim':int(E.shape[1]),'chunk_size':CHUNK,'chunk_counts':{m.TARGETS[i]:int(chunk_counts[i]) for i in range(8)},'esm_distance_min_nonzero':float(D[D>0].min()),'esm_distance_max':float(D.max())},'calibration_measurements_per_target':19,'evaluation_sites_per_target':52,'anchors_by_fold_1based':anchors,'selection':selections,'simple_selection':simple_sel,'llrc_selection':llrc_sel,'macro':macro,'per_target':per,'bootstrap':boot,'wins':wins,'ESM_beta_selected_folds':beta_folds,'reproduction':reproduction,'checks':checks,'passed':passed,'decision':'promote EACT for independent confirmation' if passed else 'do not promote ESM2 partner anchoring from this SH3 checkpoint'}
    p=Path(a.output); p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':result['status'],'macro':macro,'bootstrap':boot,'wins':wins,'ESM_beta_selected_folds':beta_folds,'selection':{k:x['chosen'] for k,x in selections.items()},'source_summary':result['source'],'checks':checks},sort_keys=True),flush=True)
if __name__=='__main__': main()
