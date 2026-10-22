#!/usr/bin/env python3
"""Audit generated ProteinMPNN family-scaffold candidates, WITHOUT using fitness.

Checks position restrictions, within-reference mutation support and paired
sample differences. Does NOT assert multi-substitution epistasis/additivity,
binding affinity, docking scores, stability or de novo success.
"""
import argparse,json,csv
from pathlib import Path

def parse_fasta(path):
    records=[]
    header=None
    for line in path.read_text().splitlines():
        if line.startswith(">"):header=line[1:]
        elif line.strip() and header is not None:
            records.append((header,line.strip()))
            header=None
    return records

def run():
    p=argparse.ArgumentParser()
    p.add_argument("--dir",type=Path,required=True)
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--workbook",type=Path,required=True)
    args=p.parse_args()
    d=args.dir
    settings=json.loads((d/"design_prior_benchmark.json").read_text())
    from scripts.experiments.run_v19_reference_kernel_jun_confirmation import (
        load_jun_panels, DATA_SHA, PARTNER_SHA, sha)
    assert sha(args.workbook)==DATA_SHA
    partner_table=args.repo/"audit_sources/v49/jun_partners.tsv"
    assert sha(partner_table)==PARTNER_SHA
    seqs,ref,names,keys,values,nall=load_jun_panels(args.workbook,partner_table)
    allowed={(int(pos),mut) for pos,wt,mut in keys}

    report={"status":"MPNN_PAIRED_SCaffold_DESIGN_AUDIT","generations_per_arm":4,
        "validation":"Sequence integrity only. No 3D docking, no refold, no wet-lab outcomes for combinatorial designs.",
        "cases":{}}
    for target,details in settings["structures"].items():
        lower=target.lower()
        named={"FOS":"1fos","JUN":"1jun","ATF2":"1t2k"}[target]
        files={arm:d/f"generated_{lower}_{arm}"/"seqs"/f"{named}.fa"
               for arm in ("baseline","guided")}
        seqs={arm:parse_fasta(path) for arm,path in files.items()}
        native=seqs["baseline"][0][1]
        assert len(native)>0 and seqs["guided"][0][1]==native
        mapping={int(v)-1 for v in details["mapping"]["reference_1based_to_pdb_1based"].values()}
        assert len(mapping)==29
        revmapping={int(v)-1:int(k) for k,v in details["mapping"]
                    ["reference_1based_to_pdb_1based"].items()}
        aligned={arm:[] for arm in seqs}
        for arm,records in seqs.items():
            assert len(records)==5, (target,arm,len(records))
            for header,sequence in records[1:]:
                assert len(sequence)==len(native)
                changed=[i for i,(a,b) in enumerate(zip(native,sequence)) if a!=b]
                assert set(changed).issubset(mapping), (
                    "Off-support residue was changed by generated design",target,arm,changed)
                inside=sum((revmapping[i],sequence[i]) in allowed for i in changed)
                aligned[arm].append({"n_substitutions":len(changed),
                                     "substitutions_observed_as_single_mutant_in_assay":inside,
                                     "substitutions_outside_v49_panel":len(changed)-inside,
                                     "changed_positions_in_PDB_zero_based":changed,
                                     "native_and_generated_equal":sequence==native})
        diffs=[sum(a!=b for a,b in zip(seqs["baseline"][i+1][1],seqs["guided"][i+1][1]))
               for i in range(4)]
        report["cases"][target]={"baseline":aligned["baseline"],"guided":aligned["guided"],
                                 "paired_generated_sequence_hamming_distances":diffs,
                                 "pairs_that_differ":sum(k>0 for k in diffs),
                                 "same_structure_same_sampling_seed":True,
                                 "native_sequence_length":len(native),
                                 "designable_structurally_aligned_sites":len(mapping)}
    out=d/"generated_candidate_integrity.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({c:{"n_pairs_changed":v["pairs_that_differ"],
           "baseline_n_mutations":[q["n_substitutions"] for q in v["baseline"]],
           "guided_n_mutations":[q["n_substitutions"] for q in v["guided"]]}
           for c,v in report["cases"].items()},indent=2))

if __name__=="__main__":run()