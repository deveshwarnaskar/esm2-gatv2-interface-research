"""Prepare one checksum-verified train-derived PINDER pair for docking.

Uses native geometry solely to define an interface-conditioned hard decoy task.
No sequence labels, model outputs, validation or final holdout enter selection.
"""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from Bio.PDB import PDBParser
from Bio.Data.PDBData import protein_letters_3to1

def chain(path):
    model=next(PDBParser(QUIET=True).get_structure(path.stem,str(path)).get_models())
    chains=list(model.get_chains())
    if len(chains)!=1:raise ValueError('expected one PINDER monomer chain')
    residues=[r for r in chains[0] if r.id[0]==' ']
    seq=''.join(protein_letters_3to1[r.resname] for r in residues)
    return chains[0].id,residues,seq

def run(manifest,out_dir):
    doc=json.loads(Path(manifest).read_text())
    assert doc['sha256']=='1a12e6af4d1fb16ecafbb7d306f8baea51a8bcea1ce1e4eabb0c6c956bf6f0ae'
    train=sorted((r for r in doc['payload']['records'] if r['split']=='train'),key=lambda r:r['example_id'])
    assert len(train)==228
    record=train[0]
    out=Path(out_dir);out.mkdir(parents=True,exist_ok=False)
    monomers=[]
    for i,(url,expected_sha) in enumerate(zip(record['provenance']['pdb_urls'],record['source_hashes'])):
        with urlopen(url,timeout=90) as f:raw=f.read(5_000_001)
        if len(raw)>5_000_000:raise ValueError('monomer too large')
        actual=hashlib.sha256(raw).hexdigest()
        if actual!=expected_sha:raise ValueError('PINDER monomer source hash mismatch')
        path=out/f'monomer_{i}.pdb';path.write_bytes(raw)
        monomers.append((path,*chain(path),url,actual))
    by_sequence={m[3]:m for m in monomers}
    assert len(by_sequence)==2
    t=by_sequence[record['target']['sequence']]
    b=by_sequence[record['binder']['sequence']]
    (out/'target.pdb').write_bytes(t[0].read_bytes())
    (out/'binder.pdb').write_bytes(b[0].read_bytes())
    ta=np.asarray(record['target']['backbone'])[:,1,:]
    ba=np.asarray(record['binder']['backbone'])[:,1,:]
    tm=np.asarray(record['target']['atom_mask'],dtype=bool)[:,1]
    bm=np.asarray(record['binder']['atom_mask'],dtype=bool)[:,1]
    assert len(t[2])==len(ta) and len(b[2])==len(ba)
    contact=np.linalg.norm(ta[:,None,:]-ba[None,:,:],axis=-1)<=8
    contact &=tm[:,None]&bm[None,:]
    assert contact.any()
    target_idxs=sorted(np.flatnonzero(contact.sum(axis=1)>0),key=lambda i:(-int(contact[i].sum()),i))[:3]
    binder_idxs=sorted(np.flatnonzero(contact.sum(axis=0)>0),key=lambda i:(-int(contact[:,i].sum()),i))[:3]
    restraints=[]
    for role,m,idxs in [('R',t,target_idxs),('L',b,binder_idxs)]:
        for i in idxs:
            res=m[2][i]
            insertion=res.id[2].strip()
            residue=f'{m[1]}.{res.resname}.{res.id[1]}'
            if insertion:residue+=f'.{insertion}'
            restraints.append(f'{role} {residue}')
    (out/'restraints.list').write_text('\n'.join(restraints)+'\n')
    meta={'schema':1,'manifest_sha256':doc['sha256'],'split':'train','example_id':record['example_id'],
          'source_urls':[m[4] for m in monomers], 'source_sha256':[m[5] for m in monomers],
          'target_sequence_length':len(t[3]),'binder_sequence_length':len(b[3]),
          'native_ca_edges':int(contact.sum()),'restraints':restraints,
          'selection':'lexicographically first of 228 train-derived examples; geometry-only interface restraints',
          'original_validation_or_final_used':False}
    (out/'metadata.json').write_text(json.dumps(meta,sort_keys=True,indent=2)+'\n')
    (out/'source_record.json').write_text(json.dumps(record,sort_keys=True,separators=(',',':'))+'\n')
    print(record['example_id'],restraints,flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('output')
    a=p.parse_args();run(a.manifest,a.output)
