"""Check publication/source independence of V55 partner-transfer feasibility.

Read-only provenance diagnostic. Does not retune frozen outcome calculations.
"""
from __future__ import annotations
import argparse,collections,csv,hashlib,json,re
from pathlib import Path
MUT=re.compile(r"^[A-Z][A-Za-z0-9]\d+[A-Z]$")
NUM=re.compile(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
def canon(s):return re.sub(r"[^a-z0-9]+","",s.lower())
def digest(s):return hashlib.sha256(s.encode()).hexdigest()[:14]
def main(inp, prior, out):
    frozen=json.loads(prior.read_text())
    fams={x["family_id"] for x in frozen["families"]}
    table=collections.defaultdict(lambda:collections.defaultdict(list))
    with inp.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter=";")
        next(reader)
        for row in reader:
            if not NUM.fullmatch(row[6].strip()) or not NUM.fullmatch(row[8].strip()):continue
            if float(row[6])<=0 or float(row[8])<=0:continue
            mutate=row[2].strip()
            if not MUT.fullmatch(mutate):continue
            ident=row[0].strip().upper().split("_")
            if len(ident)!=3:continue
            c=mutate[1]
            if c in ident[1] and c not in ident[2]:
                fam,partner=canon(row[11]),canon(row[12])
            elif c in ident[2] and c not in ident[1]:
                fam,partner=canon(row[12]),canon(row[11])
            else:continue
            fid=digest(fam)
            if fid not in fams:continue
            ctx=(row[0].strip().upper(),partner,c)
            table[fid][ctx].append({
                "variant":mutate,
                "mut_value":row[6].strip(),
                "wt_value":row[8].strip(),
                "temperature":row[13].strip(),
                "reference":row[10].strip(),
            })
    results=[]
    for fid in sorted(table):
        cts=table[fid]
        qualified={key:rs for key,rs in cts.items() if len(rs)>=12}
        if len({key[1] for key in qualified})<3:continue
        for target,rows in qualified.items():
            t_refs={x["reference"] for x in rows if x["reference"]}
            sources=[r for k,v in qualified.items() if k!=target and k[1]!=target[1] for r in v]
            s_refs={x["reference"] for x in sources if x["reference"]}
            t_trip={(x["variant"],x["mut_value"],x["wt_value"],x["temperature"]) for x in rows}
            s_trip={(x["variant"],x["mut_value"],x["wt_value"],x["temperature"]) for x in sources}
            intersect=t_trip&s_trip
            results.append({
                "family_id":fid,
                "target_context_hash":digest("|".join(target)),
                "overlapping_reference_ids_count":len(t_refs&s_refs),
                "target_reference_ids_count":len(t_refs),
                "source_reference_ids_count":len(s_refs),
                "identical_variant_and_wt_mut_affinity_temperature_tuples_between_target_and_sources":len(intersect),
            })
    report={
        "scope":"Exploratory independence audit on already frozen SKEMPI source-only feasibility",
        "source_sha256":hashlib.sha256(inp.read_bytes()).hexdigest(),
        "contexts":results,
        "contexts_with_overlapping_publication_references":sum(r["overlapping_reference_ids_count"]>0 for r in results),
        "contexts_with_exact_duplicate_mutation_measurement_tuples":sum(r["identical_variant_and_wt_mut_affinity_temperature_tuples_between_target_and_sources"]>0 for r in results),
        "note":"Any shared study citation or identical variant measurements reduce independent-evidence credibility; no data or model were refit.",
    }
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--csv",type=Path,required=True)
    p.add_argument("--result",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.csv,a.result,a.out)

