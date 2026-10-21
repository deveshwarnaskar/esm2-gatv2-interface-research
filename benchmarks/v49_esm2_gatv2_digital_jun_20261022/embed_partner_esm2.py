#!/usr/bin/env python3
"""Compute official fair-esm ESM-2 8M mean-residue embeddings for the 52 JUN partner chains.

No experimental outcomes are used by the pretrained model. Official cached
weights are used with fair-esm==2.0.0. Partner table SHA is verified first.
"""
import argparse,csv,hashlib,json,os
from pathlib import Path
import numpy as np,torch
import esm
TORCH_WT_SHA_NAME="esm2_t6_8M_UR50D.pt"
PARTNER_SHA="681c0b921564964edd05b3fcfcd04260784908d725593bdfcc722cd2c05fa2da"
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    assert sha(args.table)==PARTNER_SHA
    with args.table.open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    rows=[r for r in rows if r.get('Name') and r.get('aa sequence')]
    names=[r['Name'] for r in rows]
    seqs=[r['aa sequence'].strip().upper() for r in rows]
    assert len(names)==len(set(names))
    print('partner rows',len(names),flush=True)
    model,alpha=esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()
    enc=alpha.get_batch_converter()
    vectors=[]
    with torch.inference_mode():
        for j,(n,s) in enumerate(zip(names,seqs)):
            _,_,tok=enc([(n,s)])
            rep=model(tok,repr_layers=[6])['representations'][6][0,1:1+len(s)]
            vectors.append(rep.mean(dim=0).numpy())
            if j%10==0:print(j,n,len(s),flush=True)
    data=np.stack(vectors).astype('float32')
    args.out.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(args.out,names=np.asarray(names),vectors=data)
    wt=Path(os.environ.get('TORCH_HOME',str(Path.home()/'.cache/torch')))/'hub/checkpoints'/TORCH_WT_SHA_NAME
    meta=dict(model='official_fair_esm_esm2_t6_8M_UR50D',pytorch=str(torch.__version__),
              partner_table_sha256=sha(args.table),checkpoint_sha256=sha(wt) if wt.exists() else None,
              n_partners=len(names),embedding_dim=int(data.shape[1]),pooling='unmasked_last_layer_mean_over_real_residues',
              no_assay_labels_seen=True)
    args.out.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(json.dumps(meta,indent=2),flush=True)
if __name__=='__main__':main()
