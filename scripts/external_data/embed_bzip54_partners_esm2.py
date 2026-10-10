#!/usr/bin/env python3
import argparse,json,hashlib
from pathlib import Path
import numpy as np, torch, esm
MODEL='esm2_t6_8M_UR50D'; LAYER=6
def sha(p):
 h=hashlib.sha256();
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def main():
 ap=argparse.ArgumentParser(); ap.add_argument('--sequences',required=True); ap.add_argument('--output',required=True); ap.add_argument('--metadata',required=True); a=ap.parse_args()
 seqs=json.load(open(a.sequences)); items=sorted(seqs.items()); torch.set_num_threads(8)
 model,alphabet=esm.pretrained.esm2_t6_8M_UR50D(); model.eval(); conv=alphabet.get_batch_converter(); out={}
 with torch.no_grad():
  for j in range(0,len(items),16):
   batch=items[j:j+16]; labels,strings,tok=conv(batch); r=model(tok,repr_layers=[LAYER],return_contacts=False)['representations'][LAYER]
   for i,(name,s) in enumerate(batch): out[name]=r[i,1:len(s)+1].mean(0).cpu().numpy().astype(np.float32)
 names=sorted(out); mat=np.stack([out[n] for n in names]); Path(a.output).parent.mkdir(parents=True,exist_ok=True); np.savez_compressed(a.output,names=np.array(names,dtype=object),embeddings=mat)
 ck=Path.home()/'.cache/torch/hub/checkpoints/esm2_t6_8M_UR50D.pt'
 meta={'model':MODEL,'layer':LAYER,'embedding_dim':320,'partner_count':len(names),'sequence_sha256':sha(a.sequences),'checkpoint_sha256':sha(ck) if ck.exists() else None,'novelty_claim':'NONE'}
 Path(a.metadata).write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n'); print(json.dumps(meta,sort_keys=True))
if __name__=='__main__': main()
