#!/usr/bin/env python3
from __future__ import annotations
import argparse, csv, hashlib, json
from collections import Counter, defaultdict
from pathlib import Path

PLM_FILES = {
    "train": "training_mutation_data.csv",
    "validation": "val_mutation_data.csv",
    "test": "test_mutation_data.csv",
}
ESIG_MUTATION_PMIDS = {"25910212", "31515488"}  # Sahni 2015; Fragoza 2019
MIPPI_RELEASE_DATE = "2020-05-20"

def sha(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def norm_acc(x):
    x=(x or "").strip()
    if x.lower().startswith("uniprotkb:"): x=x.split(":",1)[1]
    return x

def plm_key(row):
    rng=(row.get("Feature range(s)") or "").strip()
    if "-" not in rng: return None
    a,b=rng.split("-",1)
    if a!=b or not a.isdigit(): return None
    effect=(row.get("Feature_type") or "").strip().lower()
    if effect not in {"increasing","decreasing"}: return None
    orig=(row.get("Original sequence") or "").strip()
    result=(row.get("Resulting sequence") or "").strip()
    if len(orig)!=1 or len(result)!=1: return None
    return (norm_acc(row.get("affected_uniprot")), norm_acc(row.get("parti_uniprot")),
            int(a), orig, result, (row.get("PubMedID") or "").strip(), effect)

def build_plm_index(directory):
    idx=defaultdict(set); counts={}; pins={}
    for split,name in PLM_FILES.items():
        path=directory/name
        pins[name]=sha(path)
        n=0
        with open(path,newline="",encoding="utf-8") as f:
            for row in csv.DictReader(f):
                n+=1
                k=plm_key(row)
                if k: idx[k].add(split)
        counts[split]=n
    return idx,counts,pins

def constituent_key(unit, partner_role):
    effect="increasing" if partner_role=="increase_partner" else "decreasing"
    return (norm_acc(unit["protein"]), norm_acc(unit[partner_role]), int(unit["position"]),
            unit["wt"], unit["mut"], str(unit["pmid"]), effect)

def component_maps(screen):
    mut={m:c["family_id"] for c in screen["mutation_components"] for m in c["members"]}
    part={m:c["family_id"] for c in screen["partner_components"] for m in c["members"]}
    return mut,part

def bipartite_components(units, mutmap, partmap):
    graph=defaultdict(set)
    for u in units:
        m=("m",mutmap[u["protein"]])
        for key in ("increase_partner","decrease_partner"):
            p=("p",partmap[u[key]])
            graph[m].add(p); graph[p].add(m)
    seen=set(); comps=[]
    for node in graph:
        if node in seen: continue
        stack=[node]; seen.add(node); ms=set(); ps=set()
        while stack:
            x=stack.pop()
            (ms if x[0]=="m" else ps).add(x[1])
            for y in graph[x]:
                if y not in seen: seen.add(y); stack.append(y)
        comps.append({"mutation_families":len(ms),"partner_families":len(ps)})
    return sorted(comps,key=lambda x:(-x["mutation_families"],-x["partner_families"]))

def summarize_subset(units, mutmap, partmap):
    return {
        "units":len(units),
        "cases":len({u["case_key"] for u in units}),
        "publications":len({str(u["pmid"]) for u in units}),
        "mutated_proteins":len({u["protein"] for u in units}),
        "mutated_family_components":len({mutmap[u["protein"]] for u in units}),
        "partner_proteins":len({u[k] for u in units for k in ("increase_partner","decrease_partner")}),
        "partner_family_components":len({partmap[u[k]] for u in units for k in ("increase_partner","decrease_partner")}),
        "joint_components":len(bipartite_components(units,mutmap,partmap)),
    }

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--screen",required=True)
    ap.add_argument("--plm-directory",required=True)
    ap.add_argument("--output",required=True)
    args=ap.parse_args()
    screen_path=Path(args.screen); plm_dir=Path(args.plm_directory); out=Path(args.output)
    screen=json.loads(screen_path.read_text())
    plm,plm_counts,plm_pins=build_plm_index(plm_dir)
    mutmap,partmap=component_maps(screen)
    clean=[u for u in screen["units"] if not u["anchor_tainted"]]
    rows=[]
    obs_split_counts=Counter(); unit_class=Counter(); pmid_counts=Counter()
    for u in clean:
        inc=sorted(plm.get(constituent_key(u,"increase_partner"),set()))
        dec=sorted(plm.get(constituent_key(u,"decrease_partner"),set()))
        for s in inc: obs_split_counts[("increase",s)]+=1
        for s in dec: obs_split_counts[("decrease",s)]+=1
        any_sets=set(inc)|set(dec)
        train_overlap="train" in any_sets
        any_overlap=bool(any_sets)
        both_overlap=bool(inc and dec)
        if train_overlap: cls="PLM_TRAIN_OVERLAP"
        elif any_overlap: cls="PLM_VAL_TEST_OVERLAP_ONLY"
        else: cls="NO_PLM_EXACT_OVERLAP"
        unit_class[cls]+=1
        pmid_counts[str(u["pmid"])]+=1
        rows.append({
            "case_key":u["case_key"],"pmid":str(u["pmid"]),"protein":u["protein"],
            "increase_partner":u["increase_partner"],"decrease_partner":u["decrease_partner"],
            "increase_plm_splits":inc,"decrease_plm_splits":dec,
            "both_constituents_present_in_plm":both_overlap,"any_plm_overlap":any_overlap,
            "plm_train_overlap":train_overlap,"plm_overlap_class":cls,
            "esig_or_mutpred_source_publication":str(u["pmid"]) in ESIG_MUTATION_PMIDS,
        })
    no_plm=[u for u,r in zip(clean,rows) if not r["any_plm_overlap"]]
    no_plm_train=[u for u,r in zip(clean,rows) if not r["plm_train_overlap"]]
    no_esig=[u for u in clean if str(u["pmid"]) not in ESIG_MUTATION_PMIDS]
    strict=[u for u,r in zip(clean,rows) if (not r["any_plm_overlap"] and str(u["pmid"]) not in ESIG_MUTATION_PMIDS)]
    report={
        "schema_version":1,"novelty_claim":"NONE","model_scores_read":False,
        "screen_sha256":sha(screen_path),"plm_dataset_pins":plm_pins,"plm_split_rows":plm_counts,
        "matching_key":"exact mutated UniProt + exact partner UniProt + residue position + WT AA + mutant AA + PubMedID + effect direction",
        "known_source_boundaries":{
            "MIPPI":"IMEx release 2020-05-20; exact row-level MIPPI training file not redistributed by this audit, so this report does not certify MIPPI independence.",
            "PLM_interact":"Released Mutation_effect_dataset train/validation/test files are matched exactly.",
            "eSIG_Net":"Uses Sahni 2015 PMID 25910212 and Fragoza 2019 PMID 31515488 mutation-PPI datasets.",
            "MutPred_PPI":"Uses Sahni 2015 and Fragoza 2019 for its PPI perturbation training/evaluation corpus, plus VarChAMP in an expanded setting.",
        },
        "all_v7_clean":summarize_subset(clean,mutmap,partmap),
        "plm_exact_overlap_unit_classes":dict(unit_class),
        "plm_constituent_overlap_counts":{"|".join(k):v for k,v in sorted(obs_split_counts.items())},
        "after_excluding_any_plm_exact_overlap":summarize_subset(no_plm,mutmap,partmap),
        "after_excluding_plm_train_overlap_only":summarize_subset(no_plm_train,mutmap,partmap),
        "after_excluding_esig_mutpred_source_pmids":summarize_subset(no_esig,mutmap,partmap),
        "after_excluding_any_plm_overlap_and_esig_mutpred_pmids":summarize_subset(strict,mutmap,partmap),
        "esig_mutpred_source_pmids":sorted(ESIG_MUTATION_PMIDS),
        "clean_unit_counts_by_pmid":dict(sorted(pmid_counts.items(),key=lambda kv:(-kv[1],kv[0]))),
        "units":rows,
        "interpretation":[
            "Exact overlap with a released comparator dataset is a source-leakage audit, not a model-performance result.",
            "Absence from PLM-interact's released split files does not by itself imply absence from all of its upstream PPI pretraining data.",
            "MIPPI was trained on the 2020-05-20 IMEx mutation release; exact MIPPI row independence requires either its released training table or a historical IMEx snapshot comparison.",
            "A benchmark intended as external evidence against a comparator must exclude that comparator's training examples or label itself non-independent."
        ]
    }
    out.parent.mkdir(parents=True,exist_ok=True)
    raw=json.dumps(report,indent=2,sort_keys=True)+"\n"; out.write_text(raw)
    print(json.dumps({
        "all_v7_clean":report["all_v7_clean"],
        "plm_exact_overlap_unit_classes":report["plm_exact_overlap_unit_classes"],
        "after_excluding_any_plm_exact_overlap":report["after_excluding_any_plm_exact_overlap"],
        "after_excluding_any_plm_overlap_and_esig_mutpred_pmids":report["after_excluding_any_plm_overlap_and_esig_mutpred_pmids"],
        "result_sha256":hashlib.sha256(raw.encode()).hexdigest()
    },indent=2,sort_keys=True))

if __name__=="__main__": main()
