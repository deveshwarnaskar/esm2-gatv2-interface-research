"""Verify fixed CA-matched rigid-pose decoys with source mmCIF heavy atoms.

No model weights, masked labels or loss values are used. The first eligible
candidate per family is retained. All source bytes must match the locked
manifest hash. Side-chain alternate atoms are all checked for clashes.
"""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import FastMMCIFParser
from Bio.Data.PDBData import protein_letters_3to1
from rigid_pose_feasibility import rotation


def atoms(chain):
    seq=[];xyz=[]
    for residue in chain:
        if residue.id[0]!=' ':continue
        if residue.resname not in protein_letters_3to1:
            raise ValueError('noncanonical side-chain residue')
        seq.append(protein_letters_3to1[residue.resname])
        for atom in residue:
            choices=atom.child_dict.values() if atom.is_disordered() else (atom,)
            for choice in choices:
                if choice.element.upper() not in {'H','D'}:
                    xyz.append(choice.coord)
    return ''.join(seq),np.asarray(xyz,dtype=np.float64)


def contact_count(target_tree, moved):
    near=target_tree.query_ball_point(moved,r=5.0)
    return sum(map(len,near))


def verify_one(record, row, cached):
    ident=record['example_id']
    report={'example_id':ident,'ca_matched':row['ca_matched'],
            'all_atom_matched':False,'attempted_candidates':0}
    if not row['candidates']:
        report['reason']='no CA-matched rigid-body candidate'
        return report
    url=record['provenance']['source_url']
    path=cached/(record['pdb_id']+'-assembly1.cif')
    if not path.exists():
        with urlopen(url,timeout=120) as f: raw=f.read(25_000_001)
        if len(raw)>25_000_000:raise ValueError('assembly larger than 25 MB')
        path.write_bytes(raw)
    raw_sha=hashlib.sha256(path.read_bytes()).hexdigest()
    assert raw_sha == record['provenance']['source_sha256']
    model=next(FastMMCIFParser(QUIET=True).get_structure(ident,str(path)).get_models())
    ids=record['provenance']['entity_chains']
    chains=[]
    for id_ in ids:
        if id_ not in model:raise ValueError('selected chain missing')
        chains.append(atoms(model[id_]))
    target=next((x[1] for x in chains if x[0]==record['target']['sequence']),None)
    binder=next((x[1] for x in chains if x[0]==record['binder']['sequence']),None)
    if target is None or binder is None:raise ValueError('selected chain mismatch')
    ta=np.asarray(record['target']['backbone'],dtype=np.float64)[:,1,:]
    ba=np.asarray(record['binder']['backbone'],dtype=np.float64)[:,1,:]
    tm=np.asarray(record['target']['atom_mask'],dtype=bool)[:,1]
    bm=np.asarray(record['binder']['atom_mask'],dtype=bool)[:,1]
    t,b=ta[tm],ba[bm]
    native=np.linalg.norm(t[:,None]-b[None],axis=-1)<=8
    pivot=b[native.any(axis=0)].mean(axis=0)
    tree=cKDTree(target)
    native_contacts=contact_count(tree,binder)
    native_min=float(tree.query(binder,k=1)[0].min())
    report.update(source_sha256=raw_sha,native_heavy_contacts_5a=native_contacts,
                  native_min_heavy_distance=native_min)
    reasons=[]
    for candidate in row['candidates']:
        report['attempted_candidates']+=1
        axis=np.asarray(candidate['rotation_axis'],dtype=np.float64)
        rot=rotation(axis,np.deg2rad(candidate['angle_degrees']))
        offset=np.asarray(candidate['translation'],dtype=np.float64)
        moved=(binder-pivot)@rot.T+pivot+offset
        minimum=float(tree.query(moved,k=1)[0].min())
        if minimum<2.2:
            reasons.append({'trial':candidate['trial'],'reason':'heavy-atom clash','min_distance':minimum})
            continue
        n=contact_count(tree,moved)
        ratio=n/max(1,native_contacts)
        if not .7<=ratio<=1.3:
            reasons.append({'trial':candidate['trial'],'reason':'heavy-contact count imbalance',
                            'contact_ratio':ratio,'min_distance':minimum})
            continue
        report.update(all_atom_matched=True,trial=candidate['trial'],
                      min_heavy_distance=minimum,decoy_heavy_contacts_5a=n,
                      heavy_contact_ratio=ratio,pose=candidate)
        break
    report['candidate_rejections']=reasons
    if not report['all_atom_matched']:
        report['reason']='all CA candidates failed heavy-atom checks'
    return report


def run(manifest,ca_audit,output):
    d=json.loads(Path(manifest).read_text());a=json.loads(Path(ca_audit).read_text())
    assert a['manifest_sha256']==d['sha256'] and a['mode']=='v6'
    indexed={r['example_id']:r for r in a['rows']}
    assert len(indexed)==len(d['payload']['records'])==64
    cached=Path('pose_source_cache');cached.mkdir(exist_ok=True)
    rows=[]
    for r in d['payload']['records']:
        try:row=verify_one(r,indexed[r['example_id']],cached)
        except Exception as error:
            row={'example_id':r['example_id'],'ca_matched':indexed[r['example_id']]['ca_matched'],
                 'all_atom_matched':False,'reason':'source or parsing failure: '+str(error)[:200]}
        rows.append(row)
        print(r['example_id'],row['all_atom_matched'],row.get('reason',''),flush=True)
    report={'schema':1,'manifest_sha256':d['sha256'],'ca_audit_sha256':hashlib.sha256(Path(ca_audit).read_bytes()).hexdigest(),
            'model_scores_used_for_selection':False,'thresholds':{'min_heavy_distance_angstrom':2.2,
                'min_heavy_contact_ratio':.7,'max_heavy_contact_ratio':1.3,
                'heavy_contact_distance_angstrom':5.0},
            'all_atom_matched_count':sum(r['all_atom_matched'] for r in rows),'rows':rows}
    Path(output).write_text(json.dumps(report,sort_keys=True,separators=(',',':'))+'\n')
    print('complete',report['all_atom_matched_count'],len(rows),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('ca_audit');p.add_argument('output')
    a=p.parse_args();run(a.manifest,a.ca_audit,a.output)
