"""Score-blind diagnosis of the 15 future assembly-chain mapping rejections."""
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen
from Bio.PDB import FastMMCIFParser
from Bio.Data.PDBData import protein_letters_3to1
import numpy as np

AA=set('ACDEFGHIKLMNPQRSTVWY')

def subsequence(observed,full):
    it=iter(full)
    return all(any(c==x for x in it) for c in observed)

def diagnose(entry):
    ident=entry['id'];url=f'https://files.rcsb.org/download/{ident}-assembly1.cif'
    with urlopen(url,timeout=90) as response: raw=response.read(20_000_001)
    if len(raw)>20_000_000:raise ValueError('assembly too large')
    path=Path('future_mapping_cache')/(ident+'.cif');path.write_bytes(raw)
    model=next(FastMMCIFParser(QUIET=True).get_structure(ident,str(path)).get_models())
    groups=[]
    for i,ids in enumerate(entry['auth_asym_ids']):
        choices=[]
        for name in ids:
            c={'id':name,'present':name in model}
            if name in model:
                residues=[r for r in model[name] if r.id[0]==' ']
                bad=sorted({r.resname for r in residues if r.resname not in protein_letters_3to1})
                seq=''.join(protein_letters_3to1.get(r.resname,'X') for r in residues)
                c.update(length=len(seq),noncanonical=bad,
                         canonical=not bad and set(seq)<=AA,
                         length_ok=30<=len(seq)<=256,
                         subsequence=subsequence(seq,entry['sequences'][i]),
                         observed_prefix=seq[:40],expected_prefix=entry['sequences'][i][:40])
                c['disordered_residue_ids']=[str(r.id) for r in residues if r.is_disordered()==2][:10]
                backbone_errors=[]
                for r in residues:
                    for atom_name in ('N','CA','C'):
                        if atom_name not in r:continue
                        atom=r[atom_name]
                        if not atom.is_disordered():continue
                        options=list(atom.child_dict.values())
                        if any(a.occupancy is None for a in options):
                            backbone_errors.append([str(r.id),atom_name,'missing occupancy']);continue
                        selected=atom.selected_child
                        spread=max(float(np.linalg.norm(selected.coord-a.coord)) for a in options)
                        tied=[a for a in options if a is not selected and a.occupancy==selected.occupancy]
                        if (selected.occupancy<max(a.occupancy for a in options) or spread>1 or
                            any(np.linalg.norm(selected.coord-a.coord)>.2 for a in tied)):
                            backbone_errors.append([str(r.id),atom_name,'ambiguous',round(spread,3)])
                c['backbone_alternate_errors']=backbone_errors[:10]
            choices.append(c)
        groups.append(choices)
    return {'id':ident,'source_sha256':hashlib.sha256(raw).hexdigest(),
            'available_chain_ids':sorted(c.id for c in model)[:60],
            'expected_lengths':[len(s) for s in entry['sequences']],
            'entity_chains':groups}

def run(source,output):
    doc=json.loads(Path(source).read_text())
    rejected={x['id'] for x in json.loads(Path('future_source_snapshot/structure_audit_future.json').read_text())['rejections']
              if x['reason']=='no canonical mapped chain for entity'}
    entries=[r for r in doc['representatives'] if r['id'] in rejected]
    assert len(entries)==15
    Path('future_mapping_cache').mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(diagnose,entries))
    Path(output).write_text(json.dumps({'schema':1,'score_blind':True,
        'source_screen_sha256':doc['sha256'],'rows':rows},sort_keys=True,indent=2)+'\n')
    print('diagnosed',len(rows),flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('source');p.add_argument('output')
    a=p.parse_args();run(a.source,a.output)
