"""Apply locked all-atom and CA wrong-pose gates to train-only docked models."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser
from Bio.Data.PDBData import protein_letters_3to1
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from relax_v6_pose_control import eligible_ca

def parsed(path):
    model=next(PDBParser(QUIET=True).get_structure(path.stem,str(path)).get_models())
    result=[]
    for chain in model:
        residues=[r for r in chain if r.id[0]==' ']
        if not residues:continue
        if any(r.resname not in protein_letters_3to1 or 'CA' not in r for r in residues):
            raise ValueError('noncanonical or missing CA in docked chain')
        seq=''.join(protein_letters_3to1[r.resname] for r in residues)
        ca=np.asarray([r['CA'].coord for r in residues],dtype=float)
        heavy=np.asarray([a.coord for r in residues for a in r if a.element.upper() not in {'H','D'}],dtype=float)
        complete=sum(all(atom in r for atom in ('N','CA','C')) for r in residues)/len(residues)
        atoms_per_residue=float(np.median([sum(a.element.upper() not in {'H','D'} for a in r)
                                           for r in residues]))
        result.append((chain.id,seq,ca,heavy,
                       {'backbone_complete_fraction':complete,
                        'median_heavy_atoms_per_residue':atoms_per_residue}))
    return result

def align(moving,fixed):
    if moving.shape!=fixed.shape:raise ValueError('target shape mismatch')
    a=moving.mean(axis=0);b=fixed.mean(axis=0)
    u,_,vt=np.linalg.svd((moving-a).T@(fixed-b))
    sign=np.linalg.det(u@vt)
    rot=u@np.diag([1.,1.,sign])@vt
    rms=float(np.sqrt((((moving-a)@rot+b-fixed)**2).sum(axis=1).mean()))
    return rot,b-a@rot,rms

def audit(root,output):
    root=Path(root);record=json.loads((root/'source_record.json').read_text())
    meta=json.loads((root/'metadata.json').read_text())
    assert record['split']=='train' and meta['example_id']==record['example_id']
    native_t=next(c for c in parsed(root/'target.pdb') if c[1]==record['target']['sequence'])
    native_b=next(c for c in parsed(root/'binder.pdb') if c[1]==record['binder']['sequence'])
    paths=sorted((root/'swarm_0').glob('lightdock_*.pdb'))
    source_quality={'target':native_t[4],'binder':native_b[4]}
    if any(q['backbone_complete_fraction']<.95 or q['median_heavy_atoms_per_residue']<4
           for q in source_quality.values()):
        result={'schema':2,'train_example_id':record['example_id'],
                'status':'invalid_all_atom_source','model_scores_used':False,
                'source_quality':source_quality,'generated_model_count':len(paths),
                'generated_model_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
                'qualified_count':0,'reason':'PINDER monomers lack the heavy atoms needed for a physical pose audit'}
        Path(output).write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
        print(result['status'],source_quality,flush=True)
        return
    import torch
    ta=np.asarray(record['target']['backbone'],dtype=float)[:,1,:]
    ba=np.asarray(record['binder']['backbone'],dtype=float)[:,1,:]
    tm=np.asarray(record['target']['atom_mask'],dtype=bool)[:,1]
    bm=np.asarray(record['binder']['atom_mask'],dtype=bool)[:,1]
    assert np.allclose(native_t[2],ta,atol=.005) and np.allclose(native_b[2],ba,atol=.005)
    t,b=ta[tm],ba[bm];native=cdist(t,b)<=8
    candidates=np.flatnonzero(native.any(axis=0))
    digest=hashlib.sha256(json.dumps([49317,0,record['example_id']],sort_keys=True,separators=(',',':')).encode()).hexdigest()
    seed=int(digest[:16],16)%(2**63)
    perm=torch.randperm(len(candidates),generator=torch.Generator().manual_seed(seed))
    masked=candidates[perm[:max(1,math.ceil(len(candidates)*.15))].numpy()].tolist()
    tree=cKDTree(native_t[3]);native_contacts=sum(map(len,tree.query_ball_point(native_b[3],r=5)))
    rows=[]
    for path in paths:
        row={'file':path.name,'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
             'qualified':False}
        try:
            chains=parsed(path)
            matches_t=[c for c in chains if c[1]==record['target']['sequence']]
            matches_b=[c for c in chains if c[1]==record['binder']['sequence']]
            if len(matches_t)!=1 or len(matches_b)!=1:raise ValueError('cannot map both docked sequences')
            pred_t,pred_b=matches_t[0],matches_b[0]
            if any(q[4]['backbone_complete_fraction']<.95 or q[4]['median_heavy_atoms_per_residue']<4
                   for q in (pred_t,pred_b)):
                raise ValueError('docked model lacks all-atom coordinates')
            rot,trans,rms=align(pred_t[2],ta)
            row['target_alignment_rmsd']=rms
            if rms>.5:raise ValueError('target monomer is not a rigid source copy')
            heavy=pred_b[3]@rot+trans
            minimum=float(tree.query(heavy,k=1)[0].min())
            contacts=sum(map(len,tree.query_ball_point(heavy,r=5)))
            ratio=contacts/max(1,native_contacts)
            row.update(min_heavy_distance=minimum,heavy_contact_ratio=ratio,
                       native_heavy_contacts=native_contacts,decoy_heavy_contacts=contacts)
            if minimum<2.2:raise ValueError('heavy clash')
            if not .7<=ratio<=1.3:raise ValueError('heavy contact imbalance')
            moved=pred_b[2]@rot+trans
            metrics=eligible_ca(t,b,moved[bm],native,masked)
            if metrics is None:raise ValueError('CA receiver/degree/distance/pose gate')
            row.update(qualified=True,**metrics)
        except Exception as ex:row['reason']=str(ex)[:160]
        rows.append(row)
    result={'schema':2,'train_example_id':record['example_id'],'status':'audited_all_atom',
            'source_quality':source_quality,'model_scores_used':False,
            'mask_seed':49317,'masked_binder_ca_indices':masked,
            'candidate_count':len(rows),'qualified_count':sum(r['qualified'] for r in rows),
            'rows':rows}
    Path(output).write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
    print('qualified',result['qualified_count'],'/',len(rows),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('output')
    a=p.parse_args();audit(a.root,a.output)
