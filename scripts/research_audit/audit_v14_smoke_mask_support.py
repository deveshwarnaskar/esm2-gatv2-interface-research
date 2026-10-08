#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
import torch
from interface_esm.data.dataset import ComplexDataset
from interface_esm.model import load_small_esm2

p=argparse.ArgumentParser(); p.add_argument('--manifest',required=True); p.add_argument('--output',required=True); a=p.parse_args()
_, alphabet=load_small_esm2()
ds=ComplexDataset(a.manifest,'val',alphabet,mask_seed=49317,mask_fraction=.15,cutoff=8.0,geometry='ca')
total=0; edge1=0; edge2=0; any_edge=0; rows=[]
for i in range(len(ds)):
 s=ds[i].example
 src,dst=s.graph.edge_index
 counts=torch.bincount(dst,minlength=s.graph.n_binder)
 pos=s.mask.nonzero().flatten()
 c=counts[pos]
 total += len(pos); any_edge += int((c>=1).sum()); edge2 += int((c>=2).sum()); edge1 += int((c==1).sum())
 rows.append({'example_id':ds[i].example_id,'masked':len(pos),'masked_ge1_edge':int((c>=1).sum()),'masked_ge2_edges':int((c>=2).sum())})
out={'schema_version':1,'masked_total':total,'masked_ge1_edge':any_edge,'masked_ge2_edges':edge2,'masked_exactly1_edge':edge1,'fraction_ge1':any_edge/total,'fraction_ge2':edge2/total,'note':'post-hoc support audit only; does not change frozen V14 smoke decision','rows':rows}
open(a.output,'w').write(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n')
print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=2))
