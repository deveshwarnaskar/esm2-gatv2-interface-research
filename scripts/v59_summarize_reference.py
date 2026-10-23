"""Matched 3-seed source-derived development comparison, descriptive only."""
import argparse,json,random
from pathlib import Path
from collections import defaultdict

def average(xs):return sum(xs)/len(xs)

def run(root,out):
    ids=(7,11,23)
    runs={arm:[json.loads((root/f"v59_{arm}_seed{seed}.json").read_text())
        for seed in ids] for arm in ("lm_only","lm_gatv2")}
    signatures={r["mask_split_sha256"] for seq in runs.values() for r in seq}
    trained={r["train_count"] for seq in runs.values() for r in seq}
    dev={r["val_count"] for seq in runs.values() for r in seq}
    if len(signatures)!=1 or trained!={222} or dev!={62}:
        raise ValueError("Mismatched split or altered cohort")
    maps={arm:[{r["id"]:r for r in run["rows"]} for run in seq]
          for arm,seq in runs.items()}
    examples=sorted(maps["lm_only"][0])
    rows=[]
    for id_ in examples:
        vals={arm:[m[id_] for m in maps[arm]] for arm in maps}
        allrows=vals["lm_only"]+vals["lm_gatv2"]
        if len({r["family"] for r in allrows})!=1:
            raise ValueError("Family mismatch")
        if len({r["baseline_nll"] for r in allrows})!=1:
            raise ValueError("ESM mismatch")
        ref=allrows[0]
        lm=average([r["fused_nll"] for r in vals["lm_only"]])
        gat=average([r["fused_nll"] for r in vals["lm_gatv2"]])
        lm_top=average([r["fused_top1"] for r in vals["lm_only"]])
        gat_top=average([r["fused_top1"] for r in vals["lm_gatv2"]])
        rows.append(dict(id=id_,family=ref["family"],base=ref["baseline_nll"],
            lm=lm,gat=gat,base_top=ref["baseline_top1"],
            lm_top=lm_top,gat_top=gat_top,
            lm_minus_base=lm-ref["baseline_nll"],
            gat_minus_base=gat-ref["baseline_nll"],
            gat_minus_lm=gat-lm,
            lm_top_minus_base=lm_top-ref["baseline_top1"],
            gat_top_minus_base=gat_top-ref["baseline_top1"]))
    metrics={k:average([r[k] for r in rows]) for k in
             ("base","lm","gat","base_top","lm_top","gat_top")}
    fams=defaultdict(list)
    for row in rows:fams[row["family"]].append(row)
    families=sorted(fams)
    ci={}
    rng=random.Random(20261023)
    for field in ("lm_minus_base","gat_minus_base","gat_minus_lm",
                  "lm_top_minus_base","gat_top_minus_base"):
        boot=[]
        for i in range(4000):
            selected=[fams[families[rng.randrange(len(families))]] for _ in families]
            boot.append(average([x[field] for xs in selected for x in xs]))
        boot.sort()
        ci[field]={"mean_delta":average([x[field] for x in rows]),
                   "descriptive_95pct_family_bootstrap":[boot[100],boot[3899]]}
    gates={
      "lm_nll_gain_ge_1pct":ci["lm_minus_base"]["mean_delta"]<=-0.01*metrics["base"],
      "gat_beats_lm_at_95pct":ci["gat_minus_lm"]["descriptive_95pct_family_bootstrap"][1]<0,
      "gat_no_top1_loss":ci["gat_top_minus_base"]["mean_delta"]>=0,
    }
    report={
      "status":"SOURCE_DERIVED_DEVELOPMENT_ONLY_NO_OFFICIAL_LMDESIGN_REPRODUCTION",
      "mean_metrics":metrics,"paired_bootstrap":ci,
      "train":222,"dev":62,"family_labels":len(families),
      "official_repository":"https://github.com/BytedProtein/ByProt",
      "official_reference_commit":"dd279dc85f76ee2c28c819b71bf3911b90159f0a",
      "is_official_650m_checkpoint_reproduction":False,
      "structural_encoder":"frozen official pretrained CA-ProteinMPNN, not LM-Design's CMLM encoder",
      "language_model":"official esm2_t6_8M_UR50D frozen",
      "evaluated_task":"masked native interface residue NLL/recovery not inverse-folding accuracy",
      "experimental_binding_validation":False,
      "go_gates":{**gates,"all_pass":all(gates.values())},
      "per_complex":rows,
    }
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:report[k] for k in
                      ("mean_metrics","paired_bootstrap","go_gates")},indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();run(a.root,a.out)
