"""Locked retrospective source-only measured-response transfer feasibility.

All five candidate families are frozen by V55 pre-outcome eligibility audit. Fit
nothing on a held-out partner's measured responses. No learned neural model.
"""
from __future__ import annotations
import argparse
import collections
import csv
import hashlib
import json
import math
import re
import statistics
from pathlib import Path
from Bio.Align import PairwiseAligner

AA3=dict(zip("ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),"ARNDCEQGHILKMFPSTWYV"))
MUT=re.compile(r"^([A-Z])([A-Za-z0-9])(\d+)([A-Z])$")
NUM=re.compile(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
R=0.001987204258640832
def exactnum(x):
    x=x.strip()
    if not NUM.fullmatch(x):return None
    v=float(x)
    return v if math.isfinite(v) else None
def famname(s):return re.sub(r"[^a-z0-9]+","",s.lower())
def hashshort(s):return hashlib.sha256(s.encode()).hexdigest()[:14]
def chain_seq(path,chain):
    residues={}
    with path.open(errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM  ") or line[21]!=chain or line[12:16].strip()!="CA":continue
            n=line[17:20].strip()
            if n not in AA3:continue
            try: key=(int(line[22:26]),line[26])
            except ValueError:continue
            residues.setdefault(key,AA3[n])
    keys=sorted(residues)
    return ("".join(residues[k] for k in keys),keys)
def ranks(values):
    idx=sorted(range(len(values)),key=lambda i:values[i])
    out=[None]*len(values)
    for left in range(len(idx)):
        if out[idx[left]] is not None:continue
        right=left+1
        while right<len(idx) and values[idx[left]]==values[idx[right]]:right+=1
        r=(left+1+right)*.5
        for j in range(left,right):out[idx[j]]=r
    return out
def spearman(actual,pred):
    if len(actual)<4:return None
    x,y=ranks(actual),ranks(pred)
    xa,ya=statistics.mean(x),statistics.mean(y)
    x2=sum((v-xa)**2 for v in x)
    y2=sum((v-ya)**2 for v in y)
    if x2<1e-12 or y2<1e-12:return None
    return sum((a-xa)*(b-ya) for a,b in zip(x,y))/math.sqrt(x2*y2)
def to_ref_mapping(refseq,curseq,al):
    if refseq==curseq:return {i:i for i in range(len(curseq))}
    a=al.align(refseq,curseq)[0]
    mapping={}
    for (s1,e1),(s2,e2) in zip(*a.aligned):
        for i,j in zip(range(int(s1),int(e1)),range(int(s2),int(e2))):
            if refseq[i]==curseq[j]: mapping[j]=i
    return mapping
def main(csv_path,pdbs,screen,out):
    fixed=json.loads(screen.read_text())
    selected={f["family_sha256_prefix"] for f in fixed["families"]}
    if len(selected)!=5 or fixed["candidate_families_before_sequence_alignment"]!=5:
        raise ValueError("Screen changed from preregistered 5-family gate")
    if hashlib.sha256(csv_path.read_bytes()).hexdigest()!=fixed["source_sha256"]:
        raise ValueError("Raw source SHA differs from locked V55 screen")
    # Phase 1: construct counts/sources only. Do not select families by outcomes.
    ctx=collections.defaultdict(lambda:collections.defaultdict(list))
    invalid_temperature=0
    source_records=0
    for row in list(csv.reader(csv_path.open(encoding="utf-8-sig",newline=""),delimiter=";"))[1:]:
        kd_m,kd_w=exactnum(row[6]),exactnum(row[8])
        if kd_m is None or kd_w is None or min(kd_m,kd_w)<=0:continue
        muts=[x for x in re.split(r"[, ]+",row[2].strip()) if x]
        if len(muts)!=1:continue
        m=MUT.fullmatch(muts[0])
        if not m:continue
        key=row[0].strip().upper()
        bits=key.split("_")
        if len(bits)!=3:continue
        wt,ch,idx,mut=m.groups()
        if ch in bits[1] and ch not in bits[2]:
            family,partner=famname(row[11]),famname(row[12])
        elif ch in bits[2] and ch not in bits[1]:
            family,partner=famname(row[12]),famname(row[11])
        else:continue
        if hashshort(family) not in selected:continue
        temp=exactnum(row[13])
        if temp is None or not(273<=temp<=350):
            invalid_temperature+=1
            continue
        # Directly measured Kd ratio, NOT ESM logits and NOT ground-truth folding energy.
        delta=R*temp*math.log(kd_m/kd_w)
        if not math.isfinite(delta):continue
        context=(key,partner,ch)
        ctx[family][context].append((wt,int(idx),mut,delta,row[10].strip()))
        source_records+=1
    aligner=PairwiseAligner(mode="local")
    aligner.match_score=2
    aligner.mismatch_score=-1
    aligner.open_gap_score=-8
    aligner.extend_gap_score=-.5
    reports=[]
    family_summaries=[]
    for family in sorted(ctx):
        # Locked contexts: 12+ usable rows, >=3 distinct partners (name grouping).
        allcontexts={k:v for k,v in ctx[family].items() if len(v)>=12}
        if len({k[1] for k in allcontexts})<3:continue
        structs={}
        for k in allcontexts:
            code,partner,ch=k
            structs[k]=chain_seq(pdbs/(code[:4]+".pdb"),ch)
        ref=max(allcontexts,key=lambda k:len(allcontexts[k]))
        refseq,refkeys=structs[ref]
        ref_positions={k:i for i,k in enumerate(refkeys)}
        mapped={}
        mapped_refs={}
        for key,values in allcontexts.items():
            seq,keys=structs[key]
            local_map=to_ref_mapping(refseq,seq,aligner)
            positions={k:i for i,k in enumerate(keys)}
            cols=collections.defaultdict(list)
            for wt,index,mut,delta,reference in values:
                ix=positions.get((index," "))
                if ix is None or ix not in local_map:continue
                if seq[ix]!=wt or refseq[local_map[ix]]!=wt:continue
                cols[(local_map[ix],mut)].append((delta,reference))
            mapped[key]={k:statistics.median(a for a,_ in v) for k,v in cols.items()}
            mapped_refs[key]=cols
        nvalid=0
        for target in allcontexts:
            target_refs={record[4] for record in allcontexts[target] if record[4]}
            sources=[]
            for key,mapping in mapped_refs.items():
                if key==target or key[1]==target[1]:continue
                usable={}
                for variant,measurements in mapping.items():
                    vals=[x for x,citation in measurements if citation not in target_refs]
                    if vals:usable[variant]=statistics.median(vals)
                if usable:sources.append(usable)
            source_var=collections.defaultdict(list)
            for sv in sources:
                for var,y in sv.items():source_var[var].append(y)
            srcpred={k:statistics.median(vals) for k,vals in source_var.items()}
            baseline_constant=statistics.mean(srcpred.values()) if srcpred else 0.0
            target_obs=mapped[target]
            variants=sorted(set(target_obs)&set(srcpred))
            actual=[target_obs[v] for v in variants]
            prediction=[srcpred[v] for v in variants]
            mae=sum(abs(a-p) for a,p in zip(actual,prediction))/len(actual) if actual else None
            zeromae=sum(abs(a) for a in actual)/len(actual) if actual else None
            constmae=sum(abs(a-baseline_constant) for a in actual)/len(actual) if actual else None
            rho=spearman(actual,prediction)
            if len(variants)>=4: nvalid+=1
            reports.append({
                "family_id":hashshort(family),
                "target_context_id":hashshort("|".join(target)),
                "source_contexts":len(sources),
                "target_unique_aligned_single_variants":len(target_obs),
                "target_variants_with_source_match":len(variants),
                "source_coverage":len(variants)/len(target_obs) if target_obs else 0,
                "spearman":rho,
                "source_median_mae":mae,
                "zero_effect_mae":zeromae,
                "source_global_mean_mae":constmae,
                "difference_in_mae_vs_zero":None if mae is None else mae-zeromae,
            })
        family_summaries.append({
            "family_id":hashshort(family),
            "n_contexts":len(allcontexts),
            "n_leave_one_partner_contexts_with_4plus_exact_mutant_matches":nvalid,
        })
    matched=[r for r in reports if r["target_variants_with_source_match"]>=4 and r["spearman"] is not None]
    mae_rows=[r for r in reports if r["target_variants_with_source_match"]>=4 and r["source_median_mae"] is not None]
    res={
        "status":"POSTHOC_PUBLICATION_DISJOINT_SENSITIVITY",
        "source_sha256":fixed["source_sha256"],
        "fixed_candidate_families":len(selected),
        "families_eligible_after_temperature_and_reference_mapping":len(family_summaries),
        "eligible_exact_temperature_affinity_records_from_candidate_families":source_records,
        "invalid_temperature_or_unsupported_units":invalid_temperature,
        "held_out_contexts_assessed":len(reports),
        "held_out_contexts_with_4plus_valid_matches":len(mae_rows),
        "macro_spearman_defined":len(matched),
        "macro_spearman_mean":statistics.mean(r["spearman"] for r in matched) if matched else None,
        "macro_source_median_mae":statistics.mean(r["source_median_mae"] for r in mae_rows) if mae_rows else None,
        "macro_zero_effect_mae":statistics.mean(r["zero_effect_mae"] for r in mae_rows) if mae_rows else None,
        "macro_source_global_mean_mae":statistics.mean(r["source_global_mean_mae"] for r in mae_rows) if mae_rows else None,
        "source_outcomes_sharing_target_reference_excluded":True,
        "families":family_summaries,
        "per_heldout_context":reports,
        "limitations":[
            "No trained V49, ESM2, or GATv2. This is a source-only same-mutation median transfer check.",
            "Entire held-out partner excluded from source target-effect predictions; source context outcomes remain available.",
            "Candidate family and context criteria were frozen before this outcome check; no seed/model selected.",
            "Potential same-protein/assay literature overlap and complex family leakage remain; not independent prospective evidence.",
            "Measured affinity ratios are interaction change endpoints, not sequence-design or binder-generation success.",
            "Insufficient overlapping variants cannot be rescued by invented nearest-neighbor or synthetic targets.",
            "Legacy sealed final holdout and original PINDER test/validation were not read."
        ]
    }
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in res.items() if k!="per_heldout_context"},indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--csv",type=Path,required=True)
    p.add_argument("--pdb-dir",type=Path,required=True)
    p.add_argument("--screen",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.csv,a.pdb_dir,a.screen,a.out)

