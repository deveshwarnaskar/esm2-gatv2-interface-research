#!/usr/bin/env python3
"""Outcome-blind qualification of RCSB 1JUN NMR homodimer as assay geometry."""
import json
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1
from Bio.Align import PairwiseAligner

repo=Path(__file__).resolve().parents[2]
structure=PDBParser(QUIET=True).get_structure("1jun",str(Path(__file__).with_name("1jun.pdb")))
ref="QERIKAERKRMRNRIAASKCRKRKLERIARLEEKVKTLKAQNSELASTANMLREQVAQLKQK"
# This audit needs only known WT identity and the previously established
# 29 distinct 1-based mutation positions; no target outcome values.
positions=set(range(28,58)) # 30 candidate positions; assay has 29 of these
aligner=PairwiseAligner(mode="local",match_score=3,mismatch_score=-2,open_gap_score=-9,extend_gap_score=-1)
result={"models":len(structure),"model_0":[],"mutant_region_reference_positions":sorted(positions)}
for c in structure[0]:
    r=[x for x in c if x.id[0]==" " and "CA" in x]
    seq="".join(seq1(x.resname) for x in r)
    aligned=aligner.align(ref,seq)[0]
    ref_indices={int(i):int(j) for i,j in zip(*aligned.indices) if i>=0 and j>=0}
    result["model_0"].append({
        "chain":c.id,"seq":seq,"n_ca_residues":len(seq),
        "aligned_reference_positions":sorted(i+1 for i in ref_indices),
        "n_region_mapped":len(positions.intersection(i+1 for i in ref_indices)),
        "mismatches":[(i+1,ref[i],seq[j]) for i,j in ref_indices.items() if ref[i]!=seq[j]]
    })
print(json.dumps(result,indent=2))
