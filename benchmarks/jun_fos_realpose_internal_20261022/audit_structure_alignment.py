#!/usr/bin/env python3
"""Audit 1FOS protein chains against public JUN/bZIP mutant and partner identities."""
from pathlib import Path
import csv,sys,json
from Bio.PDB import PDBParser,Polypeptide
from Bio.SeqUtils import seq1
import numpy as np

root=Path(__file__).resolve().parents[2]
pdb=Path(__file__).with_name("1fos.pdb")
x=PDBParser(QUIET=True).get_structure("1fos",str(pdb))
print("STRUCTURE",pdb,"models",len(x),flush=True)
for c in x[0]:
    residues=[r for r in c.get_residues() if r.id[0]==" " and r.has_id("CA")]
    s="".join(seq1(r.resname,custom_map={"UNK":"X"}) for r in residues)
    print("CHAIN",c.id,"LEN",len(s),"RANGE", (residues[0].id[1],residues[-1].id[1]) if residues else None,"SEQ",s,flush=True)

# Source script returns public workbook reference, mutation identity keys, and target partner identifiers.
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import load_jun_panels
import argparse
parser=argparse.ArgumentParser(description="Audit PDB-to-JUN source mapping")
parser.add_argument("--workbook",type=Path,required=True)
args=parser.parse_args()
wb=args.workbook
partner=root/"audit_sources/v49/jun_partners.tsv"
seqs,wt,targets,keys,Y,nall=load_jun_panels(wb,partner)
print("JUN_REFERENCE",wt,flush=True)
print("TARGET_NAMES",targets,flush=True)
print("FOS_IN_TARGETS",[n for n in targets if "FOS" in n.upper()],flush=True)
print("MUTATION_KEYS_HEAD",keys[:8],flush=True)
print("MUTATION_POSITIONS",min(t[0] for t in keys),max(t[0] for t in keys),len({t[0] for t in keys}),flush=True)
for c in x[0]:
    residues=[r for r in c.get_residues() if r.id[0]==" " and r.has_id("CA")]
    s="".join(seq1(r.resname,custom_map={"UNK":"X"}) for r in residues)
    # identify exact contiguous alignments without cheating or imagining missing atoms
    if not s:continue
    matches=[(start,start+len(s)) for start in range(max(len(wt)-len(s)+1,0)) if wt[start:start+len(s)]==s]
    substr=[(start,start+length) for start in range(len(wt)) for length in range(18,min(len(s),len(wt)-start)+1)
            if wt[start:start+length] in s]
    print("CHAIN_MATCH",c.id,"FULL_MATCHES",matches,"MAX_PARTIAL_LEN",max([b-a for a,b in substr],default=0),flush=True)
from Bio.Align import PairwiseAligner
a=PairwiseAligner()
a.mode="local"
a.match_score=3
a.mismatch_score=-2
a.open_gap_score=-9
a.extend_gap_score=-1
fos=seqs["FOS"]
print("FOS_PARTNER_SEQUENCE",fos)
for name,query in [("JUN",wt),("FOS",fos)]:
    for cid in ["E","F","G","H"]:
        residues=[r for r in x[0][cid].get_residues() if r.id[0]==" " and r.has_id("CA")]
        t="".join(seq1(r.resname) for r in residues)
        alignment=a.align(query,t)[0]
        idx=alignment.indices
        good=[(int(i),int(j)) for i,j in zip(*idx) if i>=0 and j>=0 and query[i]==t[j]]
        bad=[(int(i),int(j),query[i],t[j]) for i,j in zip(*idx) if i>=0 and j>=0 and query[i]!=t[j]]
        targetpositions={k[0]-1 for k in keys}
        mutationcovered=[i for i,j in good if i in targetpositions]
        print("ALIGN",name,cid,"score",alignment.score,"n_match",len(good),"mismatch",bad[:12],
              "covered_mutation_positions",len(set(mutationcovered)),"of",len(targetpositions),
              "offsets", sorted({j-i for i,j in good})[:8],flush=True)