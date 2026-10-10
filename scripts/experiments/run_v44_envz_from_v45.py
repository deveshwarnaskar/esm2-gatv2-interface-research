#!/usr/bin/env python3
from __future__ import annotations

import argparse, json, math, random
from pathlib import Path
import numpy as np

CONTEXTS = ("OmpR", "RstA", "CpxR")
TAU = 10.0
BETA = 4.0
N_ANCHORS = 12
SEED = 20261010
BOOT_REPEATS = 20000
EXPECTED_ASSAY_SHA = {
    "OmpR": "6d445ffef97dbff762c16baa868a87073d1ce662a7df4682cf973f6b03a05412",
    "RstA": "60b9f66875a19323bad0d6191f141d4ccc05ecdc33e0af4032a2f12415796912",
    "CpxR": "26ce0e5451bc7456562f2bc58f4b7612aa1fbbe355ba0a0b9cf0edce459fc32f",
}
RR120 = {
    "OmpR": "MQENYKILVVDDDMRLRALLERYLTEQGFQVRSVANAEQMDRLLTRESFHLMVLDLMLPGEDGLSICRRLRSQSNPMPIIMVTAKGEEVDRIVGLEIGADDYIPKPFNPRELLARIRAVL",
    "RstA": "MNTIVFVEDDAEVGSLIAAYLAKHDMQVTVEPRGDQAEETILRENPDLVLLDIMLPGKDGMTICRDLRAKWSGPIVLLTSLDSDMNHILALEMGACDYILKTTPPAVLLARLRLHLRQNE",
    "CpxR": "MNKILLVDDDRELTSLLKELLEMEGFNVIVAHDGEQALDLLDDSIDLLLLDVMMPKKNGIDTLKALRQTHQTPVIMLTARGSELDRVLGLELGADDYLPKPFNDRELVARIRAILRRSHW",
}
FROZEN_DIST = {("OmpR","RstA"):77/120, ("OmpR","CpxR"):63/120, ("RstA","CpxR"):76/120}

def levenshtein(a,b):
    prev=list(range(len(b)+1))
    for i,ca in enumerate(a,1):
        cur=[i]
        for j,cb in enumerate(b,1):
            cur.append(min(cur[-1]+1, prev[j]+1, prev[j-1]+(ca!=cb)))
        prev=cur
    return prev[-1]

def dseq(a,b): return levenshtein(a,b)/max(len(a),len(b))

def rankdata(x):
    x=np.asarray(x); order=np.argsort(x,kind="mergesort"); r=np.empty(len(x),float); i=0
    while i<len(x):
        j=i+1
        while j<len(x) and x[order[j]]==x[order[i]]: j+=1
        r[order[i:j]]=0.5*((i+1)+j); i=j
    return r

def spearman(a,b):
    ra=rankdata(a); rb=rankdata(b); ra-=ra.mean(); rb-=rb.mean()
    den=math.sqrt(float(np.dot(ra,ra)*np.dot(rb,rb)))
    return float(np.dot(ra,rb)/den) if den>0 else float("nan")

def centered_rmse(a,b):
    a=np.asarray(a,float)-np.mean(a); b=np.asarray(b,float)-np.mean(b)
    return float(np.sqrt(np.mean((a-b)**2)))

def top50(a,b):
    aa=set(np.argsort(a)[-50:]); bb=set(np.argsort(b)[-50:]); return len(aa&bb)/50.0

def softmax(z):
    z=np.asarray(z,float); z-=z.max(); e=np.exp(z); return e/e.sum()

def summarize(vals):
    a=np.asarray(vals,float)
    return {"mean":float(a.mean()),"ci95":[float(np.quantile(a,.025)),float(np.quantile(a,.975))],"repeats":len(vals),"seed":SEED}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--endpoint",required=True); ap.add_argument("--output",required=True); ap.add_argument("--bootstrap-repeats",type=int,default=BOOT_REPEATS); args=ap.parse_args()
    ep=json.loads(Path(args.endpoint).read_text())
    if ep.get("analysis") != "V45 source-derived EnvZ complete-case endpoint preparation; no architecture score": raise RuntimeError("unexpected V45 analysis contract")
    if ep.get("endpoint_contract",{}).get("n_mutations") != 1121: raise RuntimeError("V45 count drift")
    if ep.get("endpoint_contract",{}).get("contexts") != list(CONTEXTS): raise RuntimeError("V45 context order drift")
    if not all(ep.get("checks",{}).values()) or not ep.get("protected_final_holdout_sealed",False): raise RuntimeError("V45 integrity check failed")
    for c in CONTEXTS:
        if ep["assays"][c]["sha256"] != EXPECTED_ASSAY_SHA[c]: raise RuntimeError(f"{c} assay hash drift")
    rec=ep["records"]
    if len(rec)!=1121: raise RuntimeError("record count drift")
    ids=np.array([int(r["mapping_index"]) for r in rec]); pos=np.array([int(r["position_domain_local_1based"]) for r in rec])
    keys=[r["mutation_key_domain_local"] for r in rec]
    if len(set(ids.tolist()))!=1121 or len(set(keys))!=1121: raise RuntimeError("duplicate mutation identity")
    Y=np.array([[float(r["wt_centered_mean_on"][c]) for r in rec] for c in CONTEXTS],float)
    if not np.isfinite(Y).all(): raise RuntimeError("nonfinite endpoint")
    for pair,ex in FROZEN_DIST.items():
        got=dseq(RR120[pair[0]],RR120[pair[1]])
        if abs(got-ex)>1e-15: raise RuntimeError(f"sequence distance drift {pair} {got}")

    folds={}; fold_arrays=[]; per={a:[] for a in ("SACT","SACT_BETA0","CONSENSUS")}; wins=0
    for hi,h in enumerate(CONTEXTS):
        si=[i for i in range(3) if i!=hi]; sn=[CONTEXTS[i] for i in si]; S=Y[si]; t=Y[hi]
        var=np.var(S,axis=0); order=np.lexsort((ids,-var)); anchors=order[:N_ANCHORS]
        em=np.ones(1121,bool); em[anchors]=False
        if em.sum()!=1109 or len(set(anchors.tolist()) & set(np.flatnonzero(em).tolist())): raise RuntimeError("access geometry failure")
        cal=((S[:,anchors]-t[anchors][None,:])**2).mean(axis=1)
        ds=np.array([dseq(RR120[h],RR120[s]) for s in sn])
        ws=softmax(-cal/TAU-BETA*ds); wb=softmax(-cal/TAU)
        ps=ws@S; pb=wb@S; pc=S.mean(axis=0)
        fm={}
        for name,pred in (("SACT",ps),("SACT_BETA0",pb),("CONSENSUS",pc)):
            mm={"spearman":spearman(t[em],pred[em]),"centered_rmse":centered_rmse(t[em],pred[em]),"top50_overlap":top50(t[em],pred[em])}
            per[name].append(mm); fm[name]=mm
        wins += int(fm["SACT"]["spearman"] > fm["SACT_BETA0"]["spearman"])
        folds[h]={"sources":sn,"anchor_mapping_indices":ids[anchors].tolist(),"anchor_mutation_keys":[keys[i] for i in anchors],"calibration_count":12,"evaluation_count":1109,"SACT_weights":{s:float(w) for s,w in zip(sn,ws)},"SACT_BETA0_weights":{s:float(w) for s,w in zip(sn,wb)},"metrics":fm}
        fold_arrays.append((t,ps,pb,em))
    macro={a:{q:float(np.mean([m[q] for m in per[a]])) for q in ("spearman","centered_rmse","top50_overlap")} for a in per}

    rng=random.Random(SEED); bs=[]; bd=[]; positions=list(range(1,61))
    for _ in range(args.bootstrap_repeats):
        sampled=[rng.choice(positions) for _ in range(60)]; sv=[]; dv=[]
        for t,ps,pb,em in fold_arrays:
            ix=[]
            for p in sampled: ix.extend(np.flatnonzero((pos==p)&em).tolist())
            ix=np.asarray(ix,int); ss=spearman(t[ix],ps[ix]); bb=spearman(t[ix],pb[ix]); sv.append(ss); dv.append(ss-bb)
        bs.append(float(np.mean(sv))); bd.append(float(np.mean(dv)))
    boot={"SACT":summarize(bs),"SACT_minus_SACT_BETA0":summarize(bd)}
    checks={
        "SACT_positive_lower_ci_gt_0":boot["SACT"]["ci95"][0]>0,
        "SACT_minus_beta0_lower_ci_gt_0":boot["SACT_minus_SACT_BETA0"]["ci95"][0]>0,
        "SACT_beats_beta0_at_least_2_of_3":wins>=2,
        "exact_1121_complete_case_missense":len(rec)==1121,
        "exact_12_calibration_each_fold":all(folds[c]["calibration_count"]==12 for c in CONTEXTS),
        "exact_1109_evaluation_each_fold":all(folds[c]["evaluation_count"]==1109 for c in CONTEXTS),
        "source_integrity":True,
        "frozen_sequence_distance_integrity":True,
        "protected_original_final_holdout_sealed":True,
    }
    passed=all(checks.values())
    out={"schema_version":1,"status":"V44_ENVZ_SACT_STRICT_REPLICATION_PASS" if passed else "V44_ENVZ_SACT_STRICT_REPLICATION_FAIL","candidate":"V44 EnvZ complete-case SACT independent replication","novelty_claim":"NONE","protected_holdout_opened":False,"endpoint_contract":ep["endpoint_contract"],"tau":TAU,"beta":BETA,"macro":macro,"bootstrap":boot,"wins_vs_beta0":wins,"folds":folds,"checks":checks,"passed":passed,"decision":"sequence-informed low-shot transfer survives independent three-context EnvZ reporter-response stress test" if passed else "preserve V44 negative; retain experimental low-shot calibrated transfer as general core and V36 SACT as JUN-specific specialization"}
    p=Path(args.output); p.parent.mkdir(parents=True,exist_ok=True); p.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"status":out["status"],"macro":macro,"bootstrap":boot,"wins_vs_beta0":wins,"checks":checks},indent=2,sort_keys=True))
if __name__=="__main__": main()
