"""Screen provisional cross-partner V49 source families for actual overlapping structures.

No mutation-effect labels are fitted; the output has only masked family IDs and
counts. Pairwise local alignment must cover enough of the shorter construct.
"""
from __future__ import annotations
import argparse
import collections
import csv
import hashlib
import json
import re
from pathlib import Path
from Bio.Align import PairwiseAligner

AA3=dict(zip(
    "ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCEQGHILKMFPSTWYV"
))
MUT=re.compile(r"^([A-Z])([A-Za-z0-9])(\d+)([A-Z])$")
FLOAT=re.compile(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")
def posfloat(s):
    if not FLOAT.fullmatch(s.strip()):return False
    try:return float(s)>0
    except ValueError:return False
def name(s):
    return re.sub(r"[^a-z0-9]+","",s.casefold())
def chain_seq(path,chain):
    residues={}
    for line in path.open(errors="replace"):
        if not line.startswith("ATOM  ") or line[21]!=chain or line[12:16].strip()!="CA":continue
        name3=line[17:20].strip()
        if name3 not in AA3: continue
        try:key=(int(line[22:26]),line[26])
        except ValueError:continue
        residues.setdefault(key,AA3[name3])
    positions=sorted(residues)
    return "".join(residues[i] for i in positions),positions
def align(a,b,aligner):
    if not a or not b:return {"aligned":0,"identity":0,"coverage":0}
    alignment=aligner.align(a,b)[0]
    aa,bb=alignment.aligned
    matched=0
    total=0
    for (starta,enda),(startb,endb) in zip(aa,bb):
        n=min(enda-starta,endb-startb)
        total+=n
        matched+=sum(x==y for x,y in zip(a[starta:starta+n],b[startb:startb+n]))
    return {"aligned":int(total),"identity":float(matched/max(total,1)),
            "coverage":float(total/min(len(a),len(b)))}
def main(src,pdbs,out):
    ctx=collections.defaultdict(lambda:collections.defaultdict(lambda:collections.Counter()))
    with src.open(encoding="utf-8-sig",newline="") as f:
        rows=csv.reader(f,delimiter=";")
        hdr=next(rows)
        if hdr[0]!="#Pdb":raise ValueError("CSV unexpected")
        for row in rows:
            if not(posfloat(row[6]) and posfloat(row[8])):continue
            mutations=[x for x in re.split(r"[, ]+",row[2].strip()) if x]
            if len(mutations)!=1:continue
            x=MUT.fullmatch(mutations[0])
            if not x:continue
            key=row[0].upper().strip()
            bits=key.split("_")
            if len(bits)!=3:continue
            wt,ch,num,aa=x.groups()
            lhs,rhs=set(bits[1]),set(bits[2])
            if ch in lhs and ch not in rhs:
                family,partner=name(row[11]),name(row[12])
            elif ch in rhs and ch not in lhs:
                family,partner=name(row[12]),name(row[11])
            else:continue
            if len(family)<3 or len(partner)<3:continue
            ctx[family][(key,partner,ch)][int(num)]+=1
    candidates={}
    for fam,contexts in ctx.items():
        eligible={key:positions for key,positions in contexts.items() if sum(positions.values())>=12}
        if len(set(key[1] for key in eligible))>=3:
            candidates[fam]=eligible
    aligner=PairwiseAligner(mode="local")
    aligner.match_score=2
    aligner.mismatch_score=-1
    aligner.open_gap_score=-8
    aligner.extend_gap_score=-.5
    summaries=[]
    for fam,contexts in candidates.items():
        item=[]
        for (key,partner,ch),positions in contexts.items():
            code=key[:4]
            sequence,keys=chain_seq(pdbs/(code+".pdb"),ch)
            item.append((key,partner,ch,sequence,keys,positions))
        pairs=[]
        for i in range(len(item)):
            for j in range(i+1,len(item)):
                a,b=item[i],item[j]
                if a[1]==b[1]:continue
                s=align(a[3],b[3],aligner)
                s["supported"]=s["aligned"]>=20 and s["identity"]>=.8 and s["coverage"]>=.6
                pairs.append(s)
        positive=sum(x["supported"] for x in pairs)
        # Align each partner to one canonical measured-chain reference; only count
        # mutation positions with explicit aligned residue correspondence.
        ref=max(item,key=lambda x:sum(x[5].values()))
        site_sets=[]
        for cur in item:
            if cur is ref:
                b_to_a={j:j for j in range(len(ref[3]))}
            else:
                al=aligner.align(ref[3],cur[3])[0]
                b_to_a={}
                for (as_,ae),(bs,be) in zip(*al.aligned):
                    for aidx,bidx in zip(range(int(as_),int(ae)),range(int(bs),int(be))):
                        if ref[3][aidx]==cur[3][bidx]:
                            b_to_a[bidx]=aidx
            mutated=set()
            for j,resid in enumerate(cur[4]):
                if resid[1]==" " and resid[0] in cur[5] and j in b_to_a:
                    mutated.add(b_to_a[j])
            site_sets.append(mutated)
        site_freq=collections.Counter(x for ss in site_sets for x in ss)
        summaries.append({
            "family_sha256_prefix":hashlib.sha256(fam.encode()).hexdigest()[:14],
            "contexts_with_12plus_rows":len(item),
            "distinct_partner_names":len({x[1] for x in item}),
            "aligned_mutation_records":sum(sum(x[5].values()) for x in item),
            "shared_mutated_sites_in_at_least_two_contexts":sum(n>=2 for n in site_freq.values()),
            "shared_mutated_sites_in_at_least_three_contexts":sum(n>=3 for n in site_freq.values()),
            "sites_mutated_in_all_contexts":sum(n==len(item) for n in site_freq.values()),
            "cross_partner_pairs_checked":len(pairs),
            "cross_partner_sequence_supported_pairs":positive,
            "pair_alignment_min_coverage":round(min((x["coverage"] for x in pairs),default=0),3),
            "pair_alignment_min_identity":round(min((x["identity"] for x in pairs),default=0),3),
            "all_partner_pairs_pass":bool(pairs) and positive==len(pairs),
        })
    result={
        "status":"PROVISIONAL_STRUCTURAL_SOURCE_FAMILY_SCREEN",
        "source_sha256":hashlib.sha256(src.read_bytes()).hexdigest(),
        "context_qualifications":"At least 12 exact single-mutant affinity records per context, three distinct partner names, mutated chain PDB local sequence aligned across partners",
        "pair_acceptance":"local aligned length>=20, residue identity>=80%, shorter-sequence coverage>=60%",
        "candidate_families_before_sequence_alignment":len(candidates),
        "candidate_families_all_cross_partner_pairs_supported":sum(x["all_partner_pairs_pass"] for x in summaries),
        "families":sorted(summaries,key=lambda r:r["aligned_mutation_records"],reverse=True),
        "caveats":[
            "Family/partner names are exploratory group keys, not proof of homologous PPI contexts.",
            "Local sequence correspondence does not prove matched wildtype assay constructs or shared experimental conditions.",
            "Only alignment opportunity was assessed; no V49 response scores or held-out labels were fitted or evaluated.",
            "Same-protein contexts used in prior development cannot automatically become independent confirmation sets.",
            "No final holdout or legacy PINDER validation/test data were accessed."
        ]
    }
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--csv",type=Path,required=True)
    p.add_argument("--pdb-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.csv,a.pdb_dir,a.out)




