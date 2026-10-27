"""Read only the named FIT or VALIDATION structures; produce canonical geometry.
No path anywhere points at the sealed test vault. No full test available.
Labels are resolved VHH native amino acids for supervised FIT loss / VALID evaluation.
"""
import argparse, csv, json, pathlib, time, re, collections, math
import torch
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1

ROOT=pathlib.Path("/mnt/d/V65_SAbDab2_20261027")
DEST=pathlib.Path("/mnt/d/V65_Kaggle_Pilot_20261027")
FOLDER={
 "fit":(ROOT/"fit_data_private","fit_metadata.csv"),
 "validation":(ROOT/"_isolated_validation_not_train","validation_metadata.csv")
}
AA="ACDEFGHIKLMNPQRSTVWY"
ATOMS=("N","CA","C","O")
def chain_atoms(chain):
 xyz=[];seq=[]
 for res in chain:
  if res.id[0]!=" ":continue
  aa=seq1(res.resname,custom_map={"UNK":"X"})
  if aa not in AA or any(a not in res for a in ATOMS):continue
  atoms=torch.tensor([res[a].coord.tolist() for a in ATOMS],dtype=torch.float32)
  if not torch.isfinite(atoms).all():continue
  xyz.append(atoms);seq.append(aa)
 if not xyz:return None
 return torch.stack(xyz), "".join(seq)

def parse_agchains(r,existing):
 field=r["agchains"].strip()
 # Various official chain notations; retain only chains explicitly listed
 # by publisher and present in the CIF.
 fields=set(re.split(r"[/,;|\s]+",field))
 if field in existing:return [field]
 ret=[ch for ch in existing if ch in fields]
 if not ret and len(field)==1 and field in existing:ret=[field]
 return ret

def main():
 p=argparse.ArgumentParser();p.add_argument("--split",choices=("fit","validation"),required=True)
 args=p.parse_args()
 root,metadata=FOLDER[args.split]
 # Ensure output is isolated and nonoverwriting.
 out=DEST/f"{args.split}_fouratom.pt"
 log=DEST/f"{args.split}_quality_report.json"
 if out.exists() or log.exists():raise FileExistsError("Frozen processed partition already exists")
 rows=list(csv.DictReader((root/metadata).open(encoding="utf-8",newline="")))
 parser=MMCIFParser(QUIET=True)
 examples=[];reject=collections.Counter();start=time.monotonic();warnings=collections.Counter()
 for i,r in enumerate(rows,1):
  try:
   st=next(parser.get_structure("x",str(root/"structures"/r["cif_file"])).get_models())
   chains={ch.id:ch for ch in st}
   heavy=r["Hchain"]
   if heavy not in chains:
    reject["missing_heavy_chain"]+=1;continue
   agids=parse_agchains(r,chains)
   agids=[ch for ch in agids if ch!=heavy]
   if not agids:reject["missing_antigen_chains"]+=1;continue
   b=chain_atoms(chains[heavy])
   antigen=[chain_atoms(chains[ch]) for ch in agids]
   antigen=[x for x in antigen if x is not None]
   if b is None or not antigen:reject["no_complete_backbone"]+=1;continue
   bcoords,bseq=b
   ac=torch.cat([x[0] for x in antigen])
   aseq="".join(x[1] for x in antigen)
   if not 70 <= len(bseq) <= 180 or len(aseq)<20:
    reject["length_bounds"]+=1;continue
   # Crop antigen by nearest distance to binder, preserving original residue order.
   ca_distance=torch.cdist(ac[:,1,:],bcoords[:,1,:])
   nearest=ca_distance.min(dim=1).values
   max_target=192
   if len(aseq)>max_target:
    chosen=nearest.topk(max_target,largest=False).indices.sort().values
    ac=ac[chosen]
    aseq="".join(aseq[j] for j in chosen.tolist())
   dist=torch.cdist(ac[:,1,:],bcoords[:,1,:])
   minimum=dist.min(dim=0).values
   contact=minimum<=10.0
   if int(contact.sum())<3:
    reject["less_than_3_contacts"]+=1;continue
   e=torch.nonzero(dist<=12.0,as_tuple=False)
   if not e.numel():
    reject["no_contact_edges"]+=1;continue
   # The PDB structures are native complexes: fair evaluation of inverse folding,
   # NOT experimental validation of newly designed binders.
   if len(aseq)>192 or len(bseq)>180:raise AssertionError("Cropping failed")
   x={
      "id":r["INSTANCE"],"family":r["ab_ag_cluster"],
      "target_coords":ac.contiguous(),"binder_coords":bcoords,
      "target_seq":aseq,"binder_seq":bseq,
      "contact_mask":contact.to(torch.bool),
      "edge_index":e.T.contiguous().to(torch.int32),
      "target_n":len(aseq),"binder_n":len(bseq),
   }
   examples.append(x)
  except Exception as e:
   reject["parse_exception_"+type(e).__name__]+=1
  if i%80==0:
   print(json.dumps({"split":args.split,"done":i,"total":len(rows),
                     "kept":len(examples),"seconds":round(time.monotonic()-start,1)}),flush=True)
 if len(examples)<max(25,round(0.7*len(rows))):
  raise RuntimeError(f"Excessive structural filtering {len(examples)}/{len(rows)}; no partial dataset written")
 sha=__import__("hashlib").sha256((root/metadata).read_bytes()).hexdigest()
 # Note: separate files and no test in either partition
 report={"split":args.split,"metadata_candidates":len(rows),"qualified":len(examples),
         "reject":dict(reject),"metadata_sha256":sha,
         "max_target_residues":192,"native_sequence_source":"resolved CIF residues",
         "contact_threshold_CA_A":10.0,"edge_threshold_CA_A":12.0,
         "test_archive_accessed":False,
         "seconds":round(time.monotonic()-start,2)}
 torch.save({"examples":examples,"report":report},out)
 log.write_text(json.dumps(report,indent=2)+"\n")
 print("COMPLETE",json.dumps(report),flush=True)
if __name__=="__main__":main()

