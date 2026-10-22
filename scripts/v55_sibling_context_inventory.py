"""Source-only availability check for V49-style sibling transfer in public SKEMPI2.

This does not assert equivalence of assay endpoints, constructs, mutation numbering,
or homology. No labels/prediction training or protected holdout read.
"""
from __future__ import annotations
import argparse, collections, csv, hashlib, json, math, re
from pathlib import Path

EXACT=re.compile(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
MUT=re.compile(r"^([A-Z])([A-Za-z0-9])(\d+)([A-Z])$")

def num(s):
    t=s.strip()
    if not EXACT.fullmatch(t): return None
    v=float(t)
    return v if 0<v<math.inf else None

def canonical(s):
    return re.sub(r"[^a-z0-9]+","",s.lower())

def main(input_file,output):
    group=collections.defaultdict(lambda:collections.Counter())
    pairs=collections.defaultdict(set)
    kept=0
    duplicates=collections.Counter()
    source=hashlib.sha256(input_file.read_bytes()).hexdigest()
    with input_file.open(encoding="utf-8-sig",newline="") as f:
        rows=csv.reader(f,delimiter=";")
        hdr=next(rows)
        if len(hdr)!=29 or hdr[0]!="#Pdb": raise ValueError("Wrong schema")
        for row in rows:
            if num(row[6]) is None or num(row[8]) is None: continue
            muts=[x for x in re.split(r"[, ]+",row[2].strip()) if x]
            if len(muts)!=1: continue
            m=MUT.fullmatch(muts[0])
            if not m: continue
            key=row[0].strip().upper()
            ids=key.split("_")
            if len(ids)!=3: continue
            ch=m.group(2)
            left=set(ids[1])
            right=set(ids[2])
            if ch in left and ch not in right:
                mutable,partner=canonical(row[11]),canonical(row[12])
            elif ch in right and ch not in left:
                mutable,partner=canonical(row[12]),canonical(row[11])
            else: continue
            if len(mutable)<3 or len(partner)<3: continue
            kept+=1
            group[mutable][(key,partner)]+=1
            pairs[mutable].add(partner)
            duplicates[(key,muts[0],row[6],row[8],row[10])]+=1
    family_context_counts={}
    possible_3_contexts=[]
    for family, contexts in group.items():
        qualified=[(key,partner,n) for (key,partner),n in contexts.items() if n>=12]
        unique_partners={p for _,p,_ in qualified}
        if len(unique_partners)>=3:
            possible_3_contexts.append({
                "family_name_sha256_prefix":hashlib.sha256(family.encode()).hexdigest()[:14],
                "eligible_contexts_with_12plus_rows":len(qualified),
                "different_partner_names":len(unique_partners),
                "total_eligible_rows":sum(n for _,_,n in qualified)
            })
        family_context_counts[family]=len(qualified)
    eligible_families={str(i):sum(n>=i for n in family_context_counts.values())
                       for i in (1,2,3,4,5,10)}
    report={
        "schema":"v55-provisional-v49-sibling-opportunity-v1",
        "source_sha256":source,
        "measurements_eligible_for_name_based_pair_inventory":kept,
        "mutable_protein_name_keys":len(group),
        "families_with_at_least_n_contexts_of_12_or_more_rows":eligible_families,
        "families_with_3plus_distinct_partner_names_and_12plus_rows_each":len(possible_3_contexts),
        "name_pseudonymized_candidate_count_summaries":sorted(possible_3_contexts,key=lambda d:d["total_eligible_rows"],reverse=True),
        "exact_duplicate_groups":sum(v>1 for v in duplicates.values()),
        "decision_notes":[
            "This is NOT a validated V49 transfer cohort. Protein name similarity is not sequence homology.",
            "A source family with 3 partners is only a candidate after structure residue alignment, exact reference sequence and assay endpoint harmonization.",
            "No V49 training or model evaluation was done. No held-out outcome was used to select a model.",
            "Availability of 12 measured anchors does not imply a de novo protein can supply them."
        ]
    }
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--csv",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.csv,a.out)

