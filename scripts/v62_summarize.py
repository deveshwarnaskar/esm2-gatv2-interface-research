"""Consolidate V62 diagnostic and matched retraining results.

Descriptive only. The same 62 historical development complexes have been used
to guide repeated variants. Do NOT treat these as independent test performance.
"""
import json,random
from collections import defaultdict
from pathlib import Path
ROOT=Path("/mnt/d/V62_FusionGate_CausalAudit_20261024/results")
ARMS=("gatv2","mean","only")
def avg(xs):return sum(xs)/len(xs)
def read(name):return json.loads((ROOT/name).read_text())


def arm_run(arm,scope,seed):
    label=f"v62_{scope}_{arm}_seed{seed}.json"
    d=read(label)
    return d


def summarize_group(scope,seeds):
    runs={arm:[arm_run(arm,scope,s) for s in seeds] for arm in ARMS}
    matching={tuple(sorted(r["id"] for r in obj["per_complex"])) for rr in runs.values() for obj in rr}
    if len(matching)!=1:raise ValueError("Unequal development examples")
    score_keys=("refined_recovery","refined_interface","refined_elsewhere",
                "cmlm_recovery","cmlm_interface","gate_final","corrected_wrong_prior_positions",
                "broke_right_prior_positions","total_changed")
    summary={}
    for arm,rs in runs.items():
        summary[arm]={k:avg([v["metrics"][k] for v in rs]) for k in score_keys}
    joined={}
    for arm,rs in runs.items():
        by_seed=[{v["id"]:v for v in x["per_complex"]} for x in rs]
        joined[arm]={id_:{"family":by_seed[0][id_]["family"],
                        "full":avg([v[id_]["refined_recovery"] for v in by_seed]),
                        "interface":avg([v[id_]["refined_interface"] for v in by_seed]),
                        "elsewhere":avg([v[id_]["refined_elsewhere"] for v in by_seed])}
                  for id_ in by_seed[0]}
    ids=sorted(joined["gatv2"])
    fam=defaultdict(list)
    for id_ in ids:
        a=joined["gatv2"][id_]
        b=joined["mean"][id_]
        c=joined["only"][id_]
        if not a["family"]==b["family"]==c["family"]:
            raise ValueError("Paired family mismatch")
        fam[a["family"]].append({"gat-minus-mean":a["full"]-b["full"],
                      "gat-minus-no-graph":a["full"]-c["full"],
                      "gat-minus-mean-interface":a["interface"]-b["interface"],
                      "gat-minus-no-graph-interface":a["interface"]-c["interface"]})
    families=sorted(fam)
    ci={}
    for key in ("gat-minus-mean","gat-minus-no-graph",
                "gat-minus-mean-interface","gat-minus-no-graph-interface"):
        rng=random.Random(3121)
        diff=[d[key] for f in families for d in fam[f]]
        boots=[]
        for _ in range(2500):
            selected=[fam[families[rng.randrange(len(families))]] for _ in families]
            boots.append(avg([rec[key] for group in selected for rec in group]))
        boots.sort()
        ci[key]={"diff":avg(diff),"descriptive_95pct_family_ci":[boots[62],boots[2437]]}
    return {"scope":scope,"n_seeds":len(seeds),"seeds":list(seeds),
             "macro":summary,"contrasts":ci,
             "families":len(families)}


def main():
    summary={
       "status":"V62_COMPLETE_DESCRIPTIVE_FAILURE_ANALYSIS",
       "user_original_final_holdout_untouched":True,
       "source_train":222,"source_dev":62,
       "no_publication_claim":True,
       "reused_historical_development_not_independent":True,
       "groups":[summarize_group("interface",(7,)),
                 summarize_group("midlayer",(7,11)),
                 summarize_group("12A_midlayer",(7,))],
       "gate_original_seed7_diagnostic":read("v62_gate_diagnostic_seed7.json")["iterative_gate_bias_sweep"],
       "matched_no_graph_gate_diagnostic":read("v62_gate_diagnostic_no_graph_seed7.json")["iterative_gate_bias_sweep"],
       "graph_topology":read("v62_12A_geometry_manifest.json")["distribution"],
       "graph_gradient_and_degree":read("v62_graph_gradient_degree.json"),
       "target_negative_control":read("v62_target_misregistration_seed7.json")["summary"],
       "did_official_LMDesign_650m_run":False,
       "meaning":"ESM8M structural adapter trained but target-specific GATv2 effect unproven"
    }
    # Drop per-complex arrays from gate diagnostics before committing summary.
    for k in ("gate_original_seed7_diagnostic","matched_no_graph_gate_diagnostic"):
        summary[k]={bias:{key:value for key,value in obj.items() if key!="rows"}
                    for bias,obj in summary[k].items()}
    (ROOT/"v62_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"macro":{g["scope"]:g["macro"] for g in summary["groups"]},
            "early_layer_paired_CIs":summary["groups"][1]["contrasts"],
            "target_sensitivity":summary["target_negative_control"]},indent=2))


if __name__=="__main__":
    main()
