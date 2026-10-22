"""Exploratory benign GFP homolog transfer, with measured held-out effects."""
import argparse,csv,hashlib,json,math,random,re,statistics
from collections import defaultdict
from pathlib import Path
PAT=re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])([1-9][0-9]*)([ACDEFGHIKLMNPQRSTVWY])$")

def key(s):
    m=PAT.fullmatch(str(s).strip())
    return (int(m[2]),m[1],m[3]) if m and m[1]!=m[3] else None

def read(path,gene):
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    wt=[]; single=defaultdict(list); rejected=defaultdict(int)
    with path.open(encoding="utf-8-sig",newline="") as f:
        d=csv.DictReader(f)
        if not {"aa_genotype_native","aa_genotype_pseudo"}<=set(d.fieldnames or []):
            raise ValueError("missing aligned genotype columns")
        for r in d:
            if r.get("gene",gene)!=gene:continue
            try:
                y=float(r["log_brightness"]) if "log_brightness" in r else math.log10(float(r["replicates_mean_brightness"]))
                if not math.isfinite(y):raise ValueError("nonfinite")
            except (ValueError,TypeError,OverflowError):
                rejected["signal"]+=1;continue
            n=str(r["aa_genotype_native"]).strip();p=str(r["aa_genotype_pseudo"]).strip()
            if n.lower() in {"wt","wildtype",""} and p.lower() in {"wt","wildtype",""}:
                wt.append(y);continue
            a=key(n);b=key(p)
            if not a or not b or a[1]!=b[1] or a[2]!=b[2]:
                rejected["not_same_single_mutation"]+=1;continue
            single[b].append(y)
    if not wt:raise ValueError("no measured wildtype "+gene)
    base=statistics.mean(wt)
    return {"gene":gene,"n_wt":len(wt),"n_singles":len(single),
            "effects":{k:statistics.mean(v)-base for k,v in single.items()},
            "raw_sha256":digest,"rejected":dict(rejected)}

def ranks(a):
    o=sorted(range(len(a)),key=lambda i:a[i]);r=[0.]*len(a);i=0
    while i<len(a):
        j=i+1
        while j<len(a) and a[o[i]]==a[o[j]]:j+=1
        for n in o[i:j]:r[n]=(i+1+j)/2
        i=j
    return r

def cor(a,b):
    if len(a)!=len(b) or len(a)<3:return None
    x=statistics.mean(a);y=statistics.mean(b)
    den=(sum((n-x)**2 for n in a)*sum((n-y)**2 for n in b))**0.5
    return sum((n-x)*(m-y) for n,m in zip(a,b))/den if den else None

def rho(a,b):return cor(ranks(a),ranks(b))

def metric(y,p):
    return {"spearman":rho(y,p),
            "mae_log10":statistics.mean(abs(a-b) for a,b in zip(y,p)),
            "sign_accuracy":statistics.mean((a>0)==(b>0) for a,b in zip(y,p))}

def fit(s,t,lam=1.):
    x=statistics.mean(s);y=statistics.mean(t)
    b=sum((p-x)*(q-y) for p,q in zip(s,t))/(sum((p-x)**2 for p in s)+lam)
    return y-b*x,b

def eval_pair(a,b,cal=12,repeats=30):
    keys=sorted(set(a["effects"])&set(b["effects"]))
    if len(keys)<cal+30:return {"status":"insufficient aligned samples","n_matched":len(keys)}
    rows=[(k,a["effects"][k],b["effects"][k]) for k in keys]
    trials=[]
    for trial in range(repeats):
        rng=random.Random(20261022+trial)
        sample=set(rng.sample(range(len(rows)),cal))
        anchor=[v for i,v in enumerate(rows) if i in sample]
        held=[v for i,v in enumerate(rows) if i not in sample]
        x=[v[1] for v in held];y=[v[2] for v in held]
        ac=[v[1] for v in anchor];at=[v[2] for v in anchor]
        intercept,slope=fit(ac,at)
        shift=[intercept+slope*v for v in x]
        constant=[statistics.mean(at)]*len(x)
        gate=rho(ac,at)
        guarded=shift if gate is not None and gate>0 else constant
        shuffled=x[:];rng.shuffle(shuffled)
        trials.append({"trial":trial,"anchor_rho":gate,"slope":slope,
                       "n_heldout":len(held),"methods":{
            "source_only":metric(y,x),
            "permuted_source":metric(y,shuffled),
            "target_12_mean":metric(y,constant),
            "target_12_ridge_source":metric(y,shift),
            "target_12_guarded_source":metric(y,guarded)}})
    summary={}
    for method in trials[0]["methods"]:
        summary[method]={k:statistics.mean(v["methods"][method][k] for v in trials if v["methods"][method][k] is not None)
            if any(v["methods"][method][k] is not None for v in trials) else None
            for k in ("spearman","mae_log10","sign_accuracy")}
    ci=cluster_bootstrap(keys,[b["effects"][k] for k in keys],[a["effects"][k] for k in keys])
    return {"source":a["gene"],"target":b["gene"],"matched_single_mutations":len(keys),
            "matched_aligned_positions":len({k[0] for k in keys}),
            "target_calibration":cal,"repeats":repeats,"source_only_position_bootstrap_95ci":ci,
            "summary":summary,"trials":trials,
            "status":"EXPLORATORY: not V49 or internal ESM/GAT, and not a 20-additional-mutant result"}

def cluster_bootstrap(keys, ys, predictions, draws=1500, seed=70021):
    """Descriptive 95 percent CI resampling aligned residue positions, not mutants independently."""
    grouped={}
    for idx,key in enumerate(keys):
        grouped.setdefault(key[0],[]).append(idx)
    sites=sorted(grouped)
    if len(sites)<3:
        return None
    rng=random.Random(seed)
    values=[]
    for i in range(draws):
        sample=[j for _ in sites for j in grouped[rng.choice(sites)]]
        v=rho([ys[j] for j in sample],[predictions[j] for j in sample])
        if v is not None:
            values.append(v)
    if len(values)<2:
        return None
    values.sort()
    return {"lower":values[int(0.025*(len(values)-1))],
            "upper":values[int(0.975*(len(values)-1))],
            "resampled_positions":len(sites),
            "draws":len(values),
            "note":"Exploratory clustered bootstrap, not an independent protein-family interval"}
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--av",required=True,type=Path);p.add_argument("--amac",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    av=read(args.av,"avGFP");amac=read(args.amac,"amacGFP")
    o={"task":"measured fluorescence homolog transfer, NO binder / de novo outcome",
       "assay_reference":"Somermeyer et al eLife 2022",
       "alignment":"matching author pseudo position + identical WT AA + identical mutant AA",
       "not_claimed":["V49 accuracy","GATv2 architecture improvement","20-mutant extrapolation","binding"],
       "sources":{x["gene"]:{k:v for k,v in x.items() if k!="effects"} for x in [av,amac]},
       "comparisons":[eval_pair(av,amac),eval_pair(amac,av)]}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(o,indent=2)+"\n")
    for c in o["comparisons"]:
        print(c.get("source"),"to",c.get("target"),"matching",c.get("matched_single_mutations",0))
        for name,s in c.get("summary",{}).items():
            print(name,"Spearman",s["spearman"],"MAE",s["mae_log10"],"sign",s["sign_accuracy"])
if __name__=="__main__":main()
