"""Conservative SKEMPI2 structure/mutation correspondence audit (no training).

Uses the official raw affinity table + cleaned PDB archive and never reads any
legacy PINDER test or sealed research holdout. Counts only; does not select
favorable mutations or claim predictive benefit.
"""
from __future__ import annotations
import argparse
import collections
import csv
import hashlib
import json
import math
import re
from pathlib import Path

AA3 = dict(zip(
    "ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCEQGHILKMFPSTWYV"
))
MUT = re.compile(r"^([A-Z])([A-Za-z0-9])(\d+)([A-Z])$")
EXACT = re.compile(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?",re.ASCII)

def positive_exact(v):
    v=v.strip()
    if not EXACT.fullmatch(v):
        return None
    x=float(v)
    return x if x>0 and math.isfinite(x) else None

def read_pdb(path):
    chains=collections.defaultdict(dict)
    for line in path.open(errors="replace"):
        if not line.startswith("ATOM  "): continue
        alt=line[16]
        if alt not in (" ", "A"): continue
        try:
            chain=line[21]
            index=int(line[22:26])
            atom=line[12:16].strip()
            name=line[17:20].strip().upper()
            if atom not in ("N", "CA", "C"): continue
            if name not in AA3: continue
            xyz=(float(line[30:38]),float(line[38:46]),float(line[46:54]))
            if not all(math.isfinite(v) for v in xyz): continue
        except (ValueError,IndexError):
            continue
        key=(index,line[26])
        record=chains[chain].setdefault(key, {"name":name,"atoms":{}})
        if record["name"]==name:
            record["atoms"].setdefault(atom,xyz)
    return chains

def clean_name(s):
    return re.sub(r"[^a-z0-9]+","",s.casefold())

def main(csv_path,pdb_dir,output):
    source=csv_path.read_bytes()
    records=list(csv.reader(csv_path.open(encoding="utf-8-sig",newline=""),delimiter=";"))
    header,rows=records[0],records[1:]
    if len(rows)!=7085 or header[0]!="#Pdb":
        raise ValueError("SKEMPI source unexpected or truncated")
    pdb_ids={r[0][:4].upper() for r in rows}
    parsed={}
    bad_structures=[]
    for code in sorted(pdb_ids):
        p=pdb_dir/(code+".pdb")
        if not p.exists():
            bad_structures.append(code)
            continue
        parsed[code]=read_pdb(p)
    counts=collections.Counter()
    structure_groups=collections.defaultdict(lambda:collections.Counter())
    by_interaction=collections.defaultdict(lambda:collections.Counter())
    by_names=collections.defaultdict(set)
    for row in rows:
        key=row[0].strip().upper()
        code=key[:4]
        groups=key.split("_")
        counts["rows"]+=1
        if len(groups)!=3 or not groups[1] or not groups[2]:
            counts["unsupported_complex_naming"]+=1
            continue
        if code not in parsed:
            counts["missing_pdb_file"]+=1
            continue
        chain_data=parsed[code]
        lhs=set(groups[1])
        rhs=set(groups[2])
        if (lhs & rhs) or not lhs or not rhs:
            counts["bad_partner_chain_groups"]+=1
            continue
        if not all(ch in chain_data for ch in lhs|rhs):
            counts["missing_partner_chain"]+=1
            continue
        complete_by_group=[]
        for group in (lhs,rhs):
            complete_by_group.append(sum(all(a in d["atoms"] for a in ("N","CA","C"))
                                         for ch in group for d in chain_data[ch].values()))
        if min(complete_by_group)<3:
            counts["insufficient_partner_backbone"]+=1
            continue
        counts["partner_backbones_present"]+=1
        mtext=row[2].strip()
        tokens=[z for z in re.split(r"[, ]+",mtext) if z]
        if len(tokens)!=1:
            counts["not_single_clean_mutation"]+=1
            continue
        mm=MUT.fullmatch(tokens[0])
        if not mm:
            counts["unsupported_single_mutation_notation"]+=1
            continue
        aa,ch,ipos,aa_to=mm.groups()
        if ch not in lhs|rhs:
            counts["mutation_chain_not_in_interaction"]+=1
            continue
        index=int(ipos)
        residue=chain_data[ch].get((index," ")) 
        if residue is None:
            # insertion codes might make number ambiguous; fail closed
            counts["mutation_residue_not_found"]+=1
            continue
        if AA3.get(residue["name"])!=aa:
            counts["mutation_wildtype_mismatch"]+=1
            continue
        if not all(atom in residue["atoms"] for atom in ("N","CA","C")):
            counts["mutation_backbone_incomplete"]+=1
            continue
        counts["single_mutation_wt_and_backbone_aligned"]+=1
        if positive_exact(row[6]) is None or positive_exact(row[8]) is None:
            counts["aligned_mutation_without_exact_positive_affinity"]+=1
            continue
        counts["aligned_single_exact_affinity_rows"]+=1
        by_interaction[key]["aligned_rows"]+=1
        by_interaction[key]["distinct_mutant_ids"]+=0
        by_names[key].add((clean_name(row[11]),clean_name(row[12])))
        structure_groups[key]["exact_rows"]+=1
    sizes=sorted((c["aligned_rows"] for c in by_interaction.values()), reverse=True)
    thresholds={str(x):{"interactions":sum(n>=x for n in sizes),
                        "rows":sum(n for n in sizes if n>=x)}
                for x in (1,2,5,10,12,20,50,100)}
    report={
        "schema":"v55-skempi-backbone-alignment-v1",
        "scope":"Official SKEMPI2 cleaned PDB files + CSV. Alignment eligibility only, no predictive training.",
        "source_sha256":hashlib.sha256(source).hexdigest(),
        "structure_archive_extracted":"official SKEMPI2_PDBs.tgz; no model-derived or fabricated structures",
        "pdb_files_parsed":len(parsed),
        "missing_structure_codes":bad_structures[:30],
        "counts":dict(sorted(counts.items())),
        "qualified_interactions":len(by_interaction),
        "qualified_measurements_per_interaction":thresholds,
        "largest_interaction_counts":sizes[:15],
        "limitations":[
            "Residue-number/identity and backbone correspondence is necessary, but not sufficient to establish assay construct equivalence.",
            "Experiment temperature, duplicate references, measurement method and single-mutant identity uniqueness need separate validation.",
            "No interface contact requirement or functional target/binder role assignment was inferred from structure.",
            "Protein name and PDB identifiers are not a homolog-disjoint split; do not train models with random row partitions.",
            "Original PINDER final holdout, PINDER test and original V49 targets were not opened.",
            "No structural-response model trained and no de novo sequence generation performed."
        ]
    }
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--csv",type=Path,required=True)
    p.add_argument("--pdb-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.csv,a.pdb_dir,a.out)

