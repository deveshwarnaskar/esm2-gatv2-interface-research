#!/usr/bin/env python3
from __future__ import annotations

import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

SEED = 20261011
BOOT = 20000
MANTEL_PERMUTATIONS = 5000
ALPHA = 0.05
SUPPORT = 19
TOPK = 50
AA = set("ACDEFGHIKLMNPQRSTVWY")
TARGET = "C144"
CONDITIONS = {
    "C105":"C105_400", "LY-CoV016":"CB6_400", "C144":"C144_400",
    "C002":"C002_400", "C121":"C121_400", "C135":"C135_400", "C110":"C110_400",
}
SOURCES = ["C105","LY-CoV016","C002","C121","C135","C110"]
SIMPLE = [("CONSENSUS",0.0),("NEAREST",1.0)] + [("KNN",float(k)) for k in (2,3,5,10)] + [("SOFTMAX",float(t)) for t in (0.1,1.0,10.0,100.0)] + [("FULL_RIDGE",float(x)) for x in (0.01,0.1,1.0,10.0,100.0)]
SACT = [(float(t),float(b)) for t in (0.1,1.0,10.0,100.0) for b in (0.0,0.5,1.0,2.0,4.0,8.0,16.0)]


def sha256_file(path: Path) -> str:
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()


def spearman(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    if len(a)<3 or np.std(a)==0 or np.std(b)==0: return float("nan")
    return float(np.corrcoef(rankdata(a,method="average"),rankdata(b,method="average"))[0,1])


def lev(a,b):
    if len(a)<len(b): a,b=b,a
    prev=list(range(len(b)+1))
    for i,x in enumerate(a,1):
        cur=[i]
        for j,y in enumerate(b,1): cur.append(min(cur[-1]+1,prev[j]+1,prev[j-1]+(x!=y)))
        prev=cur
    return prev[-1]


def ndist(a,b): return lev(a,b)/max(len(a),len(b))


def seq_matrix(names,seqs):
    D=np.zeros((len(names),len(names)))
    for i in range(len(names)):
        for j in range(i+1,len(names)): D[i,j]=D[j,i]=ndist(seqs[names[i]],seqs[names[j]])
    return D


def landscape_matrix(Y):
    D=np.zeros((len(Y),len(Y)))
    for i in range(len(Y)):
        for j in range(i+1,len(Y)): D[i,j]=D[j,i]=1-spearman(Y[i],Y[j])
    return D


def tri(D): return D[np.triu_indices(len(D),1)]


def mantel(Dseq,Y,seed):
    Dland=landscape_matrix(Y); y=tri(Dland); x=tri(Dseq); rho=spearman(x,y)
    rng=np.random.default_rng(seed); ge=0
    for _ in range(MANTEL_PERMUTATIONS):
        p=rng.permutation(len(Dseq)); rp=spearman(tri(Dseq[np.ix_(p,p)]),y); ge += int(rp>=rho)
    p=(1+ge)/(MANTEL_PERMUTATIONS+1)
    return {"rho":rho,"p_one_sided":p,"permutations":MANTEL_PERMUTATIONS,"eligible":bool(rho>0 and p<ALPHA)}


def support_order(Y, ids):
    var=np.var(Y,axis=0)
    return sorted(range(len(ids)), key=lambda i:(-float(var[i]), ids[i]))


def context(Y,ids):
    order=support_order(Y,ids); sup=np.asarray(order[:SUPPORT],int)
    ev=np.asarray(order[SUPPORT:],int)
    mu=Y.mean(axis=0); R=Y-mu
    return {"support":sup,"eval":ev,"mu":mu,"R":R}


def cmse(Y,target,ctx):
    a=ctx["support"]; z=target[a]-target[a].mean(); out=[]
    for row in Y:
        q=row[a]-row[a].mean(); out.append(float(np.mean((q-z)**2)))
    return np.asarray(out)


def pred_simple(c,Y,target,ctx):
    kind,p=c; mu=ctx["mu"]
    if kind=="CONSENSUS": return mu.copy()
    d=cmse(Y,target,ctx)
    if kind=="NEAREST": return Y[int(np.argmin(d))].copy()
    if kind=="KNN": return Y[np.argsort(d,kind="mergesort")[:min(int(p),len(Y))]].mean(axis=0)
    if kind=="SOFTMAX":
        z=-p*d; z-=z.max(); w=np.exp(z); w/=w.sum(); return w@Y
    if kind=="FULL_RIDGE":
        a=ctx["support"]; X=ctx["R"][:,a].T; t=target[a]-mu[a]
        dual=np.linalg.solve(X@X.T+p*np.eye(len(a)),t); w=X.T@dual; return mu+w@ctx["R"]
    raise ValueError(c)


def pred_sact(c,Y,target,ctx,dseq):
    tau,beta=c; dcal=cmse(Y,target,ctx); z=-dcal/tau-beta*np.asarray(dseq,float); z-=z.max(); w=np.exp(z); w/=w.sum(); return w@Y


def choose_models(Y,ids,Dseq):
    ac=[]; sa=[]
    for ci,c in enumerate(SIMPLE):
        vals=[]
        for h in range(len(Y)):
            keep=[i for i in range(len(Y)) if i!=h]; Yi=Y[keep]; ctx=context(Yi,ids); p=pred_simple(c,Yi,Y[h],ctx); vals.append(spearman(Y[h,ctx["eval"]],p[ctx["eval"]]))
        ac.append((float(np.mean(vals)),ci,c))
    for ci,c in enumerate(SACT):
        vals=[]
        for h in range(len(Y)):
            keep=[i for i in range(len(Y)) if i!=h]; Yi=Y[keep]; ctx=context(Yi,ids); p=pred_sact(c,Yi,Y[h],ctx,Dseq[h,keep]); vals.append(spearman(Y[h,ctx["eval"]],p[ctx["eval"]]))
        sa.append((float(np.mean(vals)),ci,c))
    ac.sort(key=lambda x:(-x[0],x[1])); sa.sort(key=lambda x:(-x[0],x[1]))
    return ac[0],sa[0]


def metrics(obs,pred):
    oc=obs-obs.mean(); pc=pred-pred.mean(); rmse=float(np.sqrt(np.mean((oc-pc)**2)))
    k=min(TOPK,len(obs)); a=set(np.argsort(-obs,kind="mergesort")[:k]); b=set(np.argsort(-pred,kind="mergesort")[:k])
    return {"spearman":spearman(obs,pred),"centered_rmse":rmse,"top50_overlap":len(a&b)/k}


def block_boot(obs,ra,base,sites):
    sites=np.asarray(sites); uniq=np.unique(sites); blocks={s:np.where(sites==s)[0] for s in uniq}; rng=np.random.default_rng(SEED)
    absvals=[]; diffs=[]
    for _ in range(BOOT):
        chosen=rng.choice(uniq,size=len(uniq),replace=True); idx=np.concatenate([blocks[s] for s in chosen])
        x=spearman(obs[idx],ra[idx]); y=spearman(obs[idx],base[idx])
        if np.isfinite(x) and np.isfinite(y): absvals.append(x); diffs.append(x-y)
    if len(absvals)<0.99*BOOT: raise RuntimeError("too many non-finite block bootstrap replicates")
    q=lambda a:[float(np.quantile(a,0.025)),float(np.quantile(a,0.975))]
    return {"unit":"RBD_position","repetitions":BOOT,"seed":SEED,"ra_spearman_ci95":q(absvals),"ra_minus_acst_ci95":q(diffs)}


def load_sequences(path):
    d={}
    for line in Path(path).read_text().splitlines():
        if not line.strip(): continue
        n,s=line.split("\t"); d[n]=s.strip().upper()
    if set(d)!=set(CONDITIONS): raise RuntimeError("partner sequence context mismatch")
    if any(not s or any(x not in AA|{"X"} for x in s) for s in d.values()): raise RuntimeError("bad partner sequence")
    if d["C105"].count("X")!=1 or any(d[n].count("X") for n in d if n!="C105"): raise RuntimeError("deposited-X contract mismatch")
    return d


def load_landscapes(path):
    df=pd.read_csv(path)
    need={"condition","library","label_site","wildtype","mutation","mut_escape_frac_epistasis_model"}
    if not need.issubset(df.columns): raise RuntimeError("outcome schema mismatch")
    df=df[df.library.astype(str)=="average"].copy(); rev={v:k for k,v in CONDITIONS.items()}; df=df[df.condition.isin(rev)].copy(); df["context"]=df.condition.map(rev)
    df["wildtype"]=df.wildtype.astype(str).str.upper(); df["mutation"]=df.mutation.astype(str).str.upper(); df["label_site"]=pd.to_numeric(df.label_site,errors="raise").astype(int)
    df=df[df.wildtype.isin(AA)&df.mutation.isin(AA)&(df.wildtype!=df.mutation)].copy(); df["id"]=df.wildtype+df.label_site.astype(str)+df.mutation
    if df.duplicated(["context","id"]).any(): raise RuntimeError("duplicate context/mutation rows")
    piv=df.pivot(index="id",columns="context",values="mut_escape_frac_epistasis_model")
    sites=df.drop_duplicates("id").set_index("id")["label_site"]
    piv=piv.reindex(columns=SOURCES+[TARGET]); piv=piv.apply(pd.to_numeric,errors="coerce")
    src=piv[SOURCES].dropna(); ids=sorted(src.index.tolist())
    if len(ids)<SUPPORT+100: raise RuntimeError("insufficient source-complete mutation cohort")
    Y=src.loc[ids,SOURCES].to_numpy(float).T
    return piv,ids,Y,sites


def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--outcomes",type=Path,required=True); ap.add_argument("--partner-sequences",type=Path,required=True); ap.add_argument("--expected-outcome-sha256",required=True); ap.add_argument("--output",type=Path,required=True); a=ap.parse_args()
    if sha256_file(a.outcomes)!=a.expected_outcome_sha256: raise RuntimeError("frozen outcome object hash mismatch")
    seqs=load_sequences(a.partner_sequences); piv,src_ids,Y,sites=load_landscapes(a.outcomes)
    Dseq=seq_matrix(SOURCES,seqs); gate=mantel(Dseq,Y,SEED); acbest,sabest=choose_models(Y,src_ids,Dseq)
    # Actual target support is source-only variance ranked; target availability can only skip missing rows, never use value magnitude.
    rank=support_order(Y,src_ids); available=[i for i in rank if np.isfinite(piv.loc[src_ids[i],TARGET])]
    if len(available)<SUPPORT+100: raise RuntimeError("insufficient target-available cohort")
    sup=np.asarray(available[:SUPPORT],int); ev=np.asarray(available[SUPPORT:],int)
    ctx={"support":sup,"eval":ev,"mu":Y.mean(axis=0),"R":Y-Y.mean(axis=0)}
    target=np.asarray([piv.loc[x,TARGET] for x in src_ids],float)
    pac=pred_simple(acbest[2],Y,target,ctx); ps=pred_sact(sabest[2],Y,target,ctx,np.asarray([ndist(seqs[TARGET],seqs[s]) for s in SOURCES]))
    use_sact=bool(gate["eligible"] and sabest[0]>acbest[0]); pra=ps if use_sact else pac.copy()
    obs=target[ev]; ra=pra[ev]; base=pac[ev]; sitev=np.asarray([int(sites.loc[src_ids[i]]) for i in ev])
    mm_ra=metrics(obs,ra); mm_ac=metrics(obs,base); boot=block_boot(obs,ra,base,sitev); delta=mm_ra["spearman"]-mm_ac["spearman"]
    if use_sact:
        if mm_ra["spearman"]>0 and boot["ra_spearman_ci95"][0]>0 and delta>0 and boot["ra_minus_acst_ci95"][0]>0: status="FINAL_CONFIRMATION_PASS"
        elif mm_ra["spearman"]<=0 or delta<0: status="FINAL_CONFIRMATION_FAIL"
        else: status="FINAL_CONFIRMATION_INCONCLUSIVE"
    else:
        if not np.array_equal(pra,pac): raise RuntimeError("fallback predictions not exact")
        if mm_ra["spearman"]>0 and boot["ra_spearman_ci95"][0]>0: status="FINAL_CONFIRMATION_PASS"
        elif mm_ra["spearman"]<=0: status="FINAL_CONFIRMATION_FAIL"
        else: status="FINAL_CONFIRMATION_INCONCLUSIVE"
    result={"schema_version":1,"status":status,"candidate":"V49 RA-SACT","target":TARGET,"sources":SOURCES,"outcome_sha256":sha256_file(a.outcomes),"support_rule":"top source-only variance, lexicographic mutation-ID ties; skip target-missing rows without inspecting magnitude","support_ids":[src_ids[i] for i in sup],"evaluation_mutations":int(len(ev)),"evaluation_positions":int(len(np.unique(sitev))),"gate":gate,"acst_inner":{"score":acbest[0],"candidate":list(acbest[2])},"sact_inner":{"score":sabest[0],"candidate":list(sabest[2])},"selected_family":"SACT" if use_sact else "ACST","ra_sact":mm_ra,"acst":mm_ac,"ra_minus_acst_spearman":delta,"bootstrap":boot,"protected_original_pinder_opened":False,"post_score_tuning":False}
    a.output.parent.mkdir(parents=True,exist_ok=True); a.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n"); print(json.dumps({k:result[k] for k in ("status","selected_family","evaluation_mutations","evaluation_positions","ra_sact","acst","ra_minus_acst_spearman","bootstrap")},sort_keys=True))

if __name__=="__main__": main()
