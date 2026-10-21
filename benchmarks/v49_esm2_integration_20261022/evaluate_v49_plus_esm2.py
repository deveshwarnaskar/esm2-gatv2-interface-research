#!/usr/bin/env python3
"""Exploratory real-data ESM-2+V49 residual benchmark; NOT GATv2 integration.

Run source-only frozen V49 prediction on the public JUN 52-context assay.
For an external, pretrained ESM-2 mutant score z, estimate a scalar residual
coefficient from only the 12 observed target-context anchor mutations:
beta = dot(z_anchor_centered, y_anchor - V49_anchor residual centered) /
       (dot(z_anchor_centered,z_anchor_centered)+lambda)
Then predict V49 + beta*(z-z_anchor_mean). This NEVER accesses target eval
outcomes until after prediction. Coefficients fixed before testing, not tuned.
"""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path
import numpy as np

def sha(path: Path)->str:
    h=hashlib.sha256()
    with path.open('rb') as f:
        for buf in iter(lambda:f.read(1<<20),b''):h.update(buf)
    return h.hexdigest()

def corrected(base:np.ndarray, calib:np.ndarray, anchor, z:np.ndarray, lam:float)->np.ndarray:
    a=np.asarray(anchor,dtype=int)
    centered=z[a]-np.mean(z[a])
    residual=calib-base[a]
    residual=residual-residual.mean()
    beta=float(np.dot(centered,residual)/(np.dot(centered,centered)+lam))
    return base + beta*(z-z[a].mean())

def run(args):
    repo=args.repo.resolve()
    bench=repo/"benchmarks/v49_external_plm_20261021"
    sys.path.insert(0,str(bench))
    sys.path.insert(0,str(repo/"src"))
    import v49_ra_sact_reference as model
    from compare_v49_jun import public_loader, external_scores, bootstrap_diff, DATA_SHA, PARTNER_SHA
    partner=repo/"audit_sources/v49/jun_partners.tsv"
    assert sha(args.workbook)==DATA_SHA, "JUN assay SHA mismatch"
    assert sha(partner)==PARTNER_SHA, "partner table SHA mismatch"
    replay=json.loads((bench/"jun_frozen_5000.json").read_text())
    assert replay["scientific_mode"]=="FROZEN" and replay["gate_permutations"]==5000
    seqs,wt,targets,keys,y,nall=public_loader(repo)(args.workbook,partner)
    assert len(targets)==52 and len(keys)==294 and y.shape==(294,52)
    Y=y.T.astype(np.float64)
    zs={}
    for name,relative in (
        ("ESM2_8M", "esm2_8m/esm2-8m_zero_shot.csv"),
        ("ESM2_150M","esm2-150m/esm2-150m_zero_shot.csv"),
    ):
        scores=external_scores(bench/relative,keys)
        zs[name]= (scores-scores.mean())/max(float(scores.std()),1e-12)
    # Predeclare comparison grid; all points reported, no target-label selection.
    lambdas=(10.,100.,1000.)
    names=["V49"]+[f"V49_PLUS_{name}_LAMBDA_{int(lam)}" for name in zs for lam in lambdas]
    perf={k:np.full(52,np.nan) for k in names}
    folds={}
    for fold in range(6):
        held=[i for i in range(52) if i%6==fold]
        src=[i for i in range(52) if i%6!=fold]
        policy=model.fit_source_policy(Y[src],[seqs[targets[j]] for j in src],gate_seed=20261010+fold,gate_permutations=5000)
        baseline=replay["folds"][str(fold)]
        assert list(policy.anchors)==baseline["anchors"], "Frozen anchor mismatch"
        assert policy.chosen["family"]==baseline["selected"]["family"], "Frozen expert mismatch"
        folds[str(fold)]={"selected":policy.chosen["family"],"anchors":list(policy.anchors),"n_train_contexts":len(src)}
        anchor=np.asarray(policy.anchors,dtype=int)
        eval_idx=np.asarray(policy.eval_indices,dtype=int)
        for i in held:
            cal=Y[i,anchor]
            base=model.predict_unseen_target(policy,Y[src],seqs[targets[i]],cal)
            obs=Y[i,eval_idx]
            perf["V49"][i]=model.spearman(obs,base[eval_idx])
            ref=replay["scores"]["RA_SACT"]["per_context"][targets[i]]
            assert abs(perf["V49"][i]-ref)<1e-10, ("V49 replay mismatch",fold,targets[i],perf["V49"][i],ref)
            for name,z in zs.items():
                for lam in lambdas:
                    p=corrected(base,cal,anchor,z,lam)
                    perf[f"V49_PLUS_{name}_LAMBDA_{int(lam)}"][i]=model.spearman(obs,p[eval_idx])
        print("verified frozen V49 fold",fold,"n_target",len(held),flush=True)
    assert all(np.isfinite(x).all() for x in perf.values())
    report={
        "status":"EXPLORATORY_V49_ESM2_INTEGRATION_COMPLETE",
        "not_a_third_model":"GATv2 is NOT part of this test: no assay-matched target-binder structures or graph inputs were supplied.",
        "interpretation":"Tests ESM-2 score residual added to frozen V49 on identical JUN mutation IDs. Does NOT test newly generated protein sequence design.",
        "data_workbook_sha256":sha(args.workbook),"n_contexts":52,"n_mutations":294,
        "n_target_calibrations":12,"n_held_out_mutations":282,
        "frozen_v49_unchanged":True,"original_protected_holdout_accessed":False,
        "selection":"All six V49 policy fits training/source-only; residual beta uses only 12 target calibration outcomes; lambda grid predeclared; evaluate all, no held-out tuning",
        "esm2_source":"Official pretrained ESM-2 8M and 150M zero-shot masked-marginal substitution score CSVs from audited October 21 benchmark",
        "metrics":{},
        "folds":folds
    }
    for name,vals in perf.items():
        row={"macro_spearman":float(vals.mean())}
        if name!="V49":
            row["difference_vs_V49"]=bootstrap_diff(vals,perf["V49"],seed=20261022,repeats=10000)
        report["metrics"][name]=row
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps(report["metrics"],indent=2),flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--repo",type=Path,required=True)
    ap.add_argument("--workbook",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    run(ap.parse_args())
