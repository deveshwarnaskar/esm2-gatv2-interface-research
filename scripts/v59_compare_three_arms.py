"""Predeclared seed-matched 3-arm LM-Design architecture adaptation audit.

Historical source-derived dev repeated across project versions: this is not
unseen or independent evidence for a publication claim. Preserve negatives.
"""
import json, random, argparse
from pathlib import Path
from collections import defaultdict

SEEDS=(7,11,23)
ARMS=("lm_only","lm_gatv2","lm_struct_gatv2","lm_struct_mean")
def avg(values): return sum(values)/len(values)

def run(root,out):
    raw={a:[json.loads((root/f"v59_{a}_seed{s}.json").read_text()) for s in SEEDS] for a in ARMS}
    hashes={v["mask_split_sha256"] for runs in raw.values() for v in runs}
    structure={v["structure_weights_sha256"] for runs in raw.values() for v in runs}
    if len(hashes)!=1 or len(structure)!=1:
        raise ValueError("Different training sources or structure checkpoints")
    if {(v["train_count"],v["val_count"]) for runs in raw.values() for v in runs}!={(222,62)}:
        raise ValueError("Changed split")
    lookup={a:[{r["id"]:r for r in run["rows"]} for run in runs] for a,runs in raw.items()}
    ids=sorted(lookup[ARMS[0]][0])
    records=[]
    for id_ in ids:
        vals={a:[m[id_] for m in lookup[a]] for a in ARMS}
        if any(len(rows)!=len(SEEDS) for rows in vals.values()):
            raise AssertionError("Bad seed-matched membership")
        per=[row for rows in vals.values() for row in rows]
        if len({x["family"] for x in per})!=1 or len({x["baseline_nll"] for x in per})!=1:
            raise ValueError("Misaligned paired complex/family/baseline")
        ref=per[0]
        item={"id":id_,"family":ref["family"],"esm_nll":ref["baseline_nll"],
              "esm_top1":ref["baseline_top1"]}
        for arm in ARMS:
            item[arm+"_nll"]=avg([r["fused_nll"] for r in vals[arm]])
            item[arm+"_top1"]=avg([r["fused_top1"] for r in vals[arm]])
        records.append(item)
    mean_fields=("esm_nll","esm_top1")+tuple(f"{a}_{x}" for a in ARMS for x in ("nll","top1"))
    means={field:avg([r[field] for r in records]) for field in mean_fields}
    contrasts={
        "struct_gat_minus_esm":("lm_struct_gatv2_nll","esm_nll"),
        "struct_gat_minus_lm_only":("lm_struct_gatv2_nll","lm_only_nll"),
        "struct_gat_minus_gat_query":("lm_struct_gatv2_nll","lm_gatv2_nll"),
        "struct_gat_minus_struct_mean":("lm_struct_gatv2_nll","lm_struct_mean_nll"),
        "struct_gat_top1_minus_esm":("lm_struct_gatv2_top1","esm_top1"),
        "struct_gat_top1_minus_lm_only":("lm_struct_gatv2_top1","lm_only_top1"),
    }
    groups=defaultdict(list)
    for rec in records:
        groups[rec["family"]].append(rec)
    families=sorted(groups)
    ci={}
    rng=random.Random(20261023)
    for key,(first,second) in contrasts.items():
        diffs=[r[first]-r[second] for r in records]
        boots=[]
        for _ in range(4000):
            selected=[groups[families[rng.randrange(len(families))]] for _ in families]
            boots.append(avg([r[first]-r[second] for gr in selected for r in gr]))
        boots.sort()
        ci[key]={"difference":avg(diffs),
                 "descriptive_95pct_family_bootstrap":[boots[99],boots[3899]]}
    go={
        "one_percent_nll_improvement":ci["struct_gat_minus_esm"]["difference"]<=-0.01*means["esm_nll"],
        "gat_outperforms_scaled_lm_ci":ci["struct_gat_minus_lm_only"]["descriptive_95pct_family_bootstrap"][1]<0,
        "gat_outperforms_structure_mean_ci":ci["struct_gat_minus_struct_mean"]["descriptive_95pct_family_bootstrap"][1]<0,
        "no_native_recovery_regression":ci["struct_gat_top1_minus_esm"]["difference"]>=0,
    }
    outobj={
      "status":"SCALED_LMDESIGN_WITH_STRUCTURAL_GATV2_TRAINED_HISTORICAL_DEVELOPMENT",
      "source":"Official BytedProtein/ByProt cloned separately; design adaptation not official replication",
      "objective":"masked native interface residue reconstruction, not interaction affinity",
      "architecture_arms":list(ARMS),"seeds":list(SEEDS),
      "n_train":222,"n_dev":len(records),"n_family_labels":len(families),
      "manifest_sha256":next(iter(hashes)),
      "pretrained_CA_ProteinMPNN_weights_sha256":next(iter(structure)),
      "mean_metrics":means,"paired_family_interval":ci,
      "development_claim_gates":{**go,"all_pass":all(go.values())},
      "no_original_test_or_sealed_holdout":True,
      "per_complex":records,
    }
    out.write_text(json.dumps(outobj,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"mean_metrics":means,"comparisons":ci,
                      "gates":outobj["development_claim_gates"]},indent=2))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    run(a.root,a.out)
