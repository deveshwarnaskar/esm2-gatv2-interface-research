"""Audit public SKEMPI 2.0 table without using experimental labels for model selection.

Counts only: this is NOT a structure-aligned model training set or a held-out evaluation.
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

EXPECTED_HEADER = (
    "#Pdb", "Mutation(s)_PDB", "Mutation(s)_cleaned",
    "iMutation_Location(s)", "Hold_out_type", "Hold_out_proteins",
    "Affinity_mut (M)", "Affinity_mut_parsed", "Affinity_wt (M)",
    "Affinity_wt_parsed", "Reference", "Protein 1", "Protein 2", "Temperature",
)
NUMERIC = re.compile(r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", re.ASCII)
MUTATION = re.compile(r"^[A-Z][A-Za-z]\d+[A-Z]$", re.ASCII)

def numeric_exact(value):
    x = value.strip()
    if not NUMERIC.fullmatch(x):
        return None
    z = float(x)
    return z if math.isfinite(z) and z > 0 else None

def main(input_file, output_file):
    raw = input_file.read_bytes()
    sha=hashlib.sha256(raw).hexdigest()
    with input_file.open(encoding="utf-8-sig", newline="") as f:
        rdr=csv.reader(f,delimiter=";")
        header=next(rdr)
        if tuple(header[:len(EXPECTED_HEADER)]) != EXPECTED_HEADER:
            raise ValueError("Unexpected or changed official SKEMPI2 schema")
        data=list(rdr)
    if len(data) < 5000:
        raise ValueError("Unexpected dataset truncation")
    width=collections.Counter(len(row) for row in data)
    if min(width)<14:
        raise ValueError(f"Invalid row schema widths: {width}")
    interactions=collections.Counter()
    structures=collections.Counter()
    mutations_per_record=collections.Counter()
    group_exact=collections.Counter()
    method_refs=collections.Counter()
    temps=collections.Counter()
    censored=collections.Counter()
    valid=0
    one=0
    dup=collections.Counter()
    clean_single=0
    all_single=0
    zero_temp=0
    for row in data:
        key=row[0].strip().upper()
        pdb=key[:4]
        structures[pdb]+=1
        interactions[key]+=1
        muts=re.split(r"[,\s]+",row[1].strip())
        muts=[m for m in muts if m]
        mutations_per_record[len(muts)]+=1
        single=(len(muts)==1)
        all_single+=single
        clean_single+=single and bool(MUTATION.fullmatch(muts[0]))
        aff_m=numeric_exact(row[6])
        aff_w=numeric_exact(row[8])
        if aff_m is None or aff_w is None:
            censored['not_exact_positive_wt_or_mut']+=1
            continue
        # raw wt and mutant dissociation constants are both finite exact numeric.
        valid+=1
        group_exact[key]+=1
        one+=single
        method_refs[row[10]]+=1
        dup[(key,row[1],row[6],row[8],row[10])]+=1
        if row[13].strip():
            temps['nonempty']+=1
        else:
            zero_temp+=1
    per_group=sorted(group_exact.values(),reverse=True)
    thresholds=[1,2,5,10,12,20,25,50,100]
    eligible={str(t):{
        "complexes":sum(c>=t for c in per_group),
        "rows":sum(c for c in per_group if c>=t),
    } for t in thresholds}
    report={
        "schema":"skempi2-raw-table-eligibility-audit-v1",
        "data_source":"https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv",
        "sha256":sha,
        "bytes":len(raw),
        "rows_total":len(data),
        "columns_header":len(header),
        "row_widths":dict(sorted(width.items())),
        "all_pdb_codes":len(structures),
        "all_interaction_keys":len(interactions),
        "single_mutant_records_by_pdb_notation":all_single,
        "single_mutant_records_with_basic_notation":clean_single,
        "mutation_count_per_row":dict(sorted(mutations_per_record.items())),
        "eligible_exact_positive_raw_affinities":valid,
        "eligible_exact_positive_single_mutant_raw_affinities":one,
        "excluded_affinity_rows":len(data)-valid,
        "excluded_affinity_reason":dict(censored),
        "eligible_complexes":len(group_exact),
        "number_of_eligible_rows_per_complex_thresholds":eligible,
        "largest_eligible_complex_counts":per_group[:15],
        "duplicate_identical_complex_mutation_affinities_reference_groups":sum(v>1 for v in dup.values()),
        "temperature_field_nonempty_count":temps["nonempty"],
        "temperature_field_empty_count":zero_temp,
        "risk_and_restrictions":[
            "No de novo training or fitness success claimed from this dataset inventory.",
            "Not all exact affinity records are independent: repeated literature, different experimental methods and protein families need deduplication.",
            "Some SKEMPI records are censored or multi-mutant: raw numeric exactness is only a first eligibility filter.",
            "Structural files, N/CA/C residue coordinates and mutation-to-sequence chain alignment NOT YET validated.",
            "Complex PDB IDs alone do NOT enforce protein-family separation, and raw rows must never be randomly split into train/validation/test.",
            "No experimental labels from this new source were used to fit or select any neural model.",
            "The original protected holdout and older PINDER validation/test were not read.",
            "For V49 source-only transfer, ≥12 exact measurements per complex is necessary but far from sufficient; matched homolog/partner contexts remain unverified."
        ]
    }
    output_file.parent.mkdir(parents=True,exist_ok=True)
    output_file.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps(report,indent=2,sort_keys=True))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--csv",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    main(a.csv,a.out)

