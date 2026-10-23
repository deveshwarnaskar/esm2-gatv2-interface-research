"""Paired three-seed component descriptions for interlayer vs mean controls."""
from __future__ import annotations
import argparse, json, random
from collections import defaultdict
from pathlib import Path


def avg(x): return sum(x)/len(x)

def run(args):
    d = {}
    for arm in ("gatv2","mean"):
        d[arm] = [
            json.loads((args.root / f"v58_{arm}_seed{s}.json").read_text())
            for s in (7,11,23)
        ]
    hashes = {r["manifest_sha256"] for runs in d.values() for r in runs}
    if len(hashes)!=1 or any((r["train"],r["val"])!=(222,62)
                            for runs in d.values() for r in runs):
        raise ValueError("Manifests or cohort changed across matched runs")
    indexes={arm:[{r["id"]:r for r in run["rows"]} for run in runs]
             for arm,runs in d.items()}
    ids=sorted(indexes["gatv2"][0])
    rows=[]
    for id_ in ids:
        ref=indexes["gatv2"][0][id_]
        for arm in ("gatv2","mean"):
            for runs in indexes[arm]:
                r=runs[id_]
                if r["family"]!=ref["family"] or r["esm_nll"]!=ref["esm_nll"]:
                    raise ValueError("Paired example mismatch")
        g=avg([r[id_]["fused_nll"] for r in indexes["gatv2"]])
        m=avg([r[id_]["fused_nll"] for r in indexes["mean"]])
        gt=avg([r[id_]["fused_top1"] for r in indexes["gatv2"]])
        mt=avg([r[id_]["fused_top1"] for r in indexes["mean"]])
        sc=avg([r[id_]["target_shuffled_nll"] for r in indexes["gatv2"]])
        rows.append(dict(id=id_,family=ref["family"],esm_nll=ref["esm_nll"],
                         esm_top1=ref["esm_top1"],gat_nll=g,mean_nll=m,
                         gat_top1=gt,mean_top1=mt,
                         gat_minus_esm=g-ref["esm_nll"],
                         gat_minus_mean=g-m,
                         gat_top1_minus_esm=gt-ref["esm_top1"],
                         native_minus_shuffled=g-sc))
    fam={}
    for row in rows:
        fam.setdefault(row["family"], []).append(row)
    families=sorted(fam)
    rng=random.Random(20261023)
    ci={}
    for col in ("gat_minus_esm","gat_minus_mean","gat_top1_minus_esm",
                "native_minus_shuffled"):
        vals=[]
        for _ in range(2500):
            chosen=[fam[families[rng.randrange(len(families))]]
                    for _ in families]
            vals.append(avg([r[col] for group in chosen for r in group]))
        vals.sort()
        ci[col]={"macro":avg([r[col] for r in rows]),
                 "95pct_family_bootstrap":[vals[62], vals[2437]]}
    means={
        "esm_nll":avg([r["esm_nll"] for r in rows]),
        "interlayer_gatv2_nll":avg([r["gat_nll"] for r in rows]),
        "interlayer_mean_nll":avg([r["mean_nll"] for r in rows]),
        "esm_top1":avg([r["esm_top1"] for r in rows]),
        "interlayer_gatv2_top1":avg([r["gat_top1"] for r in rows]),
        "interlayer_mean_top1":avg([r["mean_top1"] for r in rows]),
    }
    go={
        "gain_at_least_1pct": ci["gat_minus_esm"]["macro"] < -.01*means["esm_nll"],
        "gat_better_than_mean_at_95pct": ci["gat_minus_mean"]["95pct_family_bootstrap"][1]<0,
        "no_recovery_loss": ci["gat_top1_minus_esm"]["macro"]>=0,
        "native_registration_better_at_95pct":
             ci["native_minus_shuffled"]["95pct_family_bootstrap"][1]<0,
    }
    out={"status":"SOURCE_ONLY_DEVELOPMENT_NOT_PUBLICATION_EVIDENCE",
         "architecture":"GATv2 after frozen ESM2 layer 3 before layers 4-6",
         "n_train":222,"n_dev":62,"n_dev_family_labels":len(families),
         "seeds":[7,11,23],"mean_metrics":means,"paired_intervals":ci,
         "development_go_gates":{**go,"all_pass":all(go.values())},
         "original_final_holdout_accessed":False,"paired_rows":rows}
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"means":means,"intervals":ci,"go":out["development_go_gates"]},indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("results"))
    p.add_argument("--out",type=Path,default=Path("results/v58_summary.json"))
    run(p.parse_args())
