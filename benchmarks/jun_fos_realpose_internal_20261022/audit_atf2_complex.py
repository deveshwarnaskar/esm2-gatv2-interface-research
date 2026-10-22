"""PDB 1T2K ATF2:JUN outcome-blind coordinate alignment audit."""
from pathlib import Path
from Bio.PDB import PDBParser
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
from scripts.experiments.run_v19_reference_kernel_jun_confirmation import load_partner_table
root=Path(__file__).resolve().parents[2]
seqs=load_partner_table(root/"audit_sources/v49/jun_partners.tsv")
s=PDBParser(QUIET=True).get_structure("1t2k",str(Path(__file__).with_name("1t2k.pdb")))[0]
align=PairwiseAligner(mode="local",match_score=3,mismatch_score=-2,open_gap_score=-9,extend_gap_score=-1)
mut={i-1 for i in range(28,58)}
for c in s:
    r=[v for v in c if v.id[0]==" " and "CA" in v]
    if not r: continue
    ref="".join(seq1(x.resname) for x in r)
    print("CHAIN",c.id,"N",len(ref),"SEQ",ref,flush=True)
    for label in ("JUN","ATF2"):
        ali=align.align(seqs[label],ref)[0]
        mapping={int(i):int(j) for i,j in zip(*ali.indices) if i>=0 and j>=0}
        errs=[(i+1,seqs[label][i],ref[j]) for i,j in mapping.items() if seqs[label][i]!=ref[j]]
        print("  ALIGN",label,"score",ali.score,"n_aligned",len(mapping),"mismatches",errs[:10],"mutated_positions_covered",len(mut & set(mapping)),flush=True)
