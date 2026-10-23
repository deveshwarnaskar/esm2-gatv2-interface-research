"""V63: compare ESM2 after-layer-1 injection against after-layer-3,
using matched seed 7/11, 3 arms, same train/dev split, loss, optimizer,
target CMLM pretrained probabilities and masked native full-binder labels.

Results are descriptive on repeatedly visited 62 PINDER TRAIN-derived
development complexes. Original sealed holdout remains untouched.
"""
import json,random
from pathlib import Path
from collections import defaultdict

ROOT=Path("/mnt/d/V63_Layer1_GATv2_20261024/results")
ARMS=("gatv2","mean","only")
SEEDS=(7,11)
def avg(a):return sum(a)/len(a)

def read(layer,arm,seed):
    if layer==1:
        p=ROOT/f"v63_layer1_{arm}_seed{seed}.json"
    else:
        p=ROOT/f"v62_midlayer_{arm}_seed{seed}.json"
    obj=json.loads(p.read_text())
    if obj["after_layer"]!=layer:
        raise ValueError(f"Layer mismatch: {p}")
    if obj["seed"]!=seed or obj["arm"]!=f"cmlm_{arm}":
        raise ValueError("Arm or seed mismatch")
    return obj

def main():
    by={(layer,arm):[read(layer,arm,seed) for seed in SEEDS]
        for layer in (1,3) for arm in ARMS}
    splits={(d["train_count"],d["dev_count"],d["source_manifest_sha256"])
            for runs in by.values() for d in runs}
    if len(splits)!=1:raise ValueError("Unmatched split")
    source=list(splits)[0]
    names=set(tuple(sorted(r["id"] for r in d["per_complex"]))
              for runs in by.values() for d in runs)
    if len(names)!=1:raise ValueError("Differing proteins")
    mac={}
    for (layer,arm),runs in by.items():
        mac[f"layer{layer}_{arm}"]={
           metric:avg([d["metrics"][metric] for d in runs])
           for metric in ("refined_recovery","refined_interface",
                          "cmlm_recovery","cmlm_interface","gate_final",
                          "corrected_wrong_prior_positions",
                          "broke_right_prior_positions")}
    arrays={
       key:[{r["id"]:r for r in d["per_complex"]} for d in ds]
       for key,ds in by.items()
    }
    ids=sorted(next(iter(arrays.values()))[0])
    aligned=[]
    for id_ in ids:
        ref=arrays[(1,"gatv2")][0][id_]
        entry={"id":id_,"family":ref["family"],"n":ref["n"],"contacts":ref["contacts"]}
        for layer in (1,3):
            for arm in ARMS:
                runs=arrays[(layer,arm)]
                for metric in ("refined_recovery","refined_interface"):
                    entry[f"L{layer}_{arm}_{metric}"]=avg([r[id_][metric] for r in runs])
        aligned.append(entry)
    fam=defaultdict(list)
    for row in aligned:
        fam[row["family"]].append(row)
    famlabels=sorted(fam)
    comparisons={
        "GAT_L1_minus_L3_full":("L1_gatv2_refined_recovery","L3_gatv2_refined_recovery"),
        "GAT_L1_minus_L3_interface":("L1_gatv2_refined_interface","L3_gatv2_refined_interface"),
        "GAT_L1_minus_MEAN_L1_full":("L1_gatv2_refined_recovery","L1_mean_refined_recovery"),
        "GAT_L1_minus_NOGRAPH_L1_full":("L1_gatv2_refined_recovery","L1_only_refined_recovery"),
        "GAT_L1_minus_MEAN_L1_interface":("L1_gatv2_refined_interface","L1_mean_refined_interface"),
        "GAT_L1_minus_NOGRAPH_L1_interface":("L1_gatv2_refined_interface","L1_only_refined_interface")
    }
    ci={}
    for name,(a,b) in comparisons.items():
        differences=[row[a]-row[b] for row in aligned]
        rng=random.Random(20261024)
        samples=[]
        for _ in range(3000):
            draws=[fam[famlabels[rng.randrange(len(famlabels))]] for _ in famlabels]
            samples.append(avg([row[a]-row[b] for group in draws for row in group]))
        samples.sort()
        ci[name]={"mean_difference":avg(differences),
                  "descriptive_cluster_95pct_interval":[samples[74],samples[2924]]}
    out={
       "status":"V63_ACTUAL_LAYER1_VS_LAYER3_PAIRED_6_NEW_6_EXISTING_TRAINED_RUNS",
       "frozen_training_source_sha256":source[2],
       "train_complexes":source[0],"dev_complexes":source[1],
       "seeds":list(SEEDS),"comparison_architectures":list(ARMS),
       "layers_compared":[1,3],
       "injection_definition":"after indexed ESM transformer layer, before remaining ESM layers and LM head",
       "esm_8m_transformer_blocks":6,
       "full_binder_5_pass_refinement":True,
       "macro_metrics":mac,"paired_contrasts":ci,
       "family_labels":len(famlabels),
       "independent_test_or_original_final_holdout_used":False,
       "historical_development_reused_repeatedly":True,
       "publication_claim":False,
       "per_complex_paired":aligned
    }
    (ROOT/"v63_layer1_vs3_summary.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"macro":mac,"comparisons":ci,
                      "n_families":len(famlabels)},indent=2))

if __name__=="__main__":
    main()
