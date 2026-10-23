"""Nine-run full-sequence, three-arm, seed-matched CMLM comparison."""
from __future__ import annotations
import argparse,json,random
from collections import defaultdict
from pathlib import Path
ARMS=("cmlm_only","cmlm_gatv2","cmlm_mean")
SEEDS=(7,11,23)
def mean(values):return sum(values)/len(values)


def run(root,out):
    runs={arm:[json.loads((root/f"v61_anchored_{arm}_seed{s}.json").read_text())
               for s in SEEDS] for arm in ARMS}
    sha={run["source_manifest_sha256"] for arm_runs in runs.values() for run in arm_runs}
    if len(sha)!=1:raise ValueError("Different cohort")
    if {(r["train_count"],r["dev_count"]) for arr in runs.values() for r in arr}!={(222,62)}:
        raise ValueError("Unmatched train/dev cohort")
    indices={arm:[{row["id"]:row for row in run["rows"]} for run in rs]
             for arm,rs in runs.items()}
    ids=sorted(indices["cmlm_only"][0])
    rows=[]
    for id_ in ids:
        group=[ix[id_] for xs in indices.values() for ix in xs]
        if len({r["family"] for r in group})!=1 or len({r["prior_full_sequence_recovery"] for r in group})!=1:
            raise ValueError("Mismatch among identical development cases")
        base=group[0]
        item={"id":id_,"family":base["family"],"length":base["length"],
              "pretrained_CMLM_recovery":base["prior_full_sequence_recovery"]}
        for arm in ARMS:
            item[arm+"_recovery"]=mean([ix[id_]["refined_full_sequence_recovery"] for ix in indices[arm]])
            item[arm+"_first"]=mean([ix[id_]["first_pass_recovery"] for ix in indices[arm]])
        item["GATv2_minus_CMLM"]=item["cmlm_gatv2_recovery"]-item["pretrained_CMLM_recovery"]
        item["GATv2_minus_MEAN"]=item["cmlm_gatv2_recovery"]-item["cmlm_mean_recovery"]
        item["GATv2_minus_no_graph"]=item["cmlm_gatv2_recovery"]-item["cmlm_only_recovery"]
        rows.append(item)
    summaries={key:mean([r[key] for r in rows]) for key in
           ("pretrained_CMLM_recovery","cmlm_only_recovery",
            "cmlm_gatv2_recovery","cmlm_mean_recovery",
            "cmlm_gatv2_first")}
    fam=defaultdict(list)
    for row in rows:fam[row["family"]].append(row)
    families=sorted(fam)
    diffs={}
    for col in ("GATv2_minus_CMLM","GATv2_minus_MEAN","GATv2_minus_no_graph"):
        rng=random.Random(24680)
        vals=[]
        for _ in range(3500):
            sample=[fam[families[rng.randrange(len(families))]] for _ in families]
            vals.append(mean([r[col] for group in sample for r in group]))
        vals.sort()
        diffs[col]={"macro_gain":mean([r[col] for r in rows]),
                    "descriptive_family_cluster_95pct_interval":[vals[87],vals[3412]]}
    out_obj={
       "status":"THREE_ARM_COMPLETE_BINDER_ITERATIVE_DESCRIPTIVE_DEVELOPMENT_ONLY",
       "architecture":"actual pretrained CMLM encoder+decoder/ESM2 8M structural attention; optional GATv2 or mean",
       "train":222,"dev":62,"development_family_labels":len(families),
       "seeds":list(SEEDS),"seed_count":3,"five_step_full_binder":True,
       "historical_split_sha256":next(iter(sha)),
       "macro_full_sequence_recovery":summaries,
       "paired_differences":diffs,
       "claim_gate":{
          "positive_refined_vs_original_CMLM":diffs["GATv2_minus_CMLM"]["descriptive_family_cluster_95pct_interval"][0]>0,
          "gatv2_better_than_mean":diffs["GATv2_minus_MEAN"]["descriptive_family_cluster_95pct_interval"][0]>0,
          "gatv2_better_than_no_graph":diffs["GATv2_minus_no_graph"]["descriptive_family_cluster_95pct_interval"][0]>0
       },
       "protected_holdout_accessed":False,
       "not_independent_test_set":True,
       "not_published_LMDesign_650M":True,
       "rows":rows,
    }
    out_obj["claim_gate"]["pass"]=all(out_obj["claim_gate"].values())
    out.write_text(json.dumps(out_obj,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"macro":summaries,"pairs":diffs,"gates":out_obj["claim_gate"]},indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    run(args.root,args.out)
