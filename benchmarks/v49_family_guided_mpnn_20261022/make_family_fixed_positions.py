#!/usr/bin/env python3
"""Prepare native ProteinMPNN fixed positions for in-family scaffold redesign.

Only structurally mapped mutation positions with V49 response support are
allowed to vary; all other binder positions are fixed to the known reference
PDB construct. Other protein chains are outside the designed chain set.
"""
from pathlib import Path
import argparse,json,sys
def main():
    p=argparse.ArgumentParser()
    p.add_argument("--benchmark",type=Path,required=True)
    p.add_argument("--mpnn-dir",type=Path,required=True)
    p.add_argument("--pdb-dir",type=Path,required=True)
    p.add_argument("--out-dir",type=Path,required=True)
    a=p.parse_args()
    sys.path.insert(0,str(a.mpnn_dir))
    from protein_mpnn_utils import parse_PDB
    results=json.loads(a.benchmark.read_text())
    for partner,s in results["structures"].items():
        parsed=parse_PDB(str(a.pdb_dir/s["pdb"]))[0]
        chain=s["binder_chain"]
        chains={name[-1]:seq for name,seq in parsed.items()
                if name.startswith("seq_chain_")}
        indices={int(v) for v in s["mapping"]["reference_1based_to_pdb_1based"].values()}
        assert len(indices)==29
        assert indices.issubset(set(range(1,len(chains[chain])+1)))
        fixed={c:([i for i in range(1,len(seq)+1) if i not in indices]
                   if c==chain else []) for c,seq in chains.items()}
        assert all(i not in fixed[chain] for i in indices)
        outfile=a.out_dir/f"{partner.lower()}_fixed_nonassayed_positions.jsonl"
        outfile.write_text(json.dumps({parsed["name"]:fixed})+"\n")
        print(partner,parsed["name"],chain,
              "mutation_supported_sites",len(indices),
              "frozen_positions",len(fixed[chain]),
              "file",outfile)
if __name__=="__main__":main()
