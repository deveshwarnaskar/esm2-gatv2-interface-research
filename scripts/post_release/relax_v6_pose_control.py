"""Score-blind, rigid translation rescue of locked V6 wrong-pose candidates.

The correction searches a bounded outward/tangential grid, keeping all V6 CA
receiver, degree, distance, displacement and contact-overlap gates. It also
requires the pre-existing all-heavy-atom clash and contact-balance gates.
No sequence labels or model predictions are read.
"""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from Bio.PDB import FastMMCIFParser
from all_atom_pose_audit import atoms, contact_count
from rigid_pose_feasibility import rotation

def offsets(normal):
    axis=np.eye(3)[np.argmin(np.abs(normal))]
    u=np.cross(normal,axis);u/=np.linalg.norm(u)
    v=np.cross(normal,u)
    tangents=[(0.,0.),(.5,0.),(-.5,0.),(0.,.5),(0.,-.5),
              (1.,0.),(-1.,0.),(0.,1.),(0.,-1.),
              (.5,.5),(.5,-.5),(-.5,.5),(-.5,-.5)]
    for radial in np.arange(0,3.001,.25):
        for a,b in tangents:
            yield radial*normal+a*u+b*v,round(float(radial),2),a,b

def eligible_ca(t,b,moved,native,masked_indices):
    d=cdist(t,moved);decoy=d<=8;nd=native.sum(axis=0);degree=decoy.sum(axis=0)
    n=int(native.sum());k=int(decoy.sum());interface=nd>0
    if not k or abs(k-n)/n>.2:return None
    if any(degree[i]==0 for i in masked_indices):return None
    if abs(int((degree>0).sum())-int(interface.sum()))/int(interface.sum())>.2:return None
    if float(abs(degree[masked_indices]-nd[masked_indices]).mean())>1:return None
    q=float(np.max(abs(np.quantile(d[decoy],np.linspace(0,1,11))-
                       np.quantile(cdist(t,b)[native],np.linspace(0,1,11)))))
    if q>1.5:return None
    j=float((decoy&native).sum()/(decoy|native).sum())
    if j>.5 or d.min()<4:return None
    rms=float(np.sqrt(((moved[interface]-b[interface])**2).sum(axis=1).mean()))
    if rms<3.5:return None
    return {'decoy_edges':k,'masked_mean_degree_error':float(abs(degree[masked_indices]-nd[masked_indices]).mean()),
            'receiver_count_fraction_error':abs(int((degree>0).sum())-int(interface.sum()))/int(interface.sum()),
            'distance_quantile_error':q,'contact_jaccard':j,'min_ca_distance':float(d.min()),
            'interface_rmsd':rms}

def one(record,row,cache):
    result={'example_id':record['example_id'],'candidate_count':len(row['candidates']),
            'all_atom_matched':False,'grid_checks':0,'clash_free_checks':0,
            'heavy_balanced_checks':0}
    if not row['candidates']:
        result['reason']='no original CA candidate';return result
    path=cache/(record['pdb_id']+'-assembly1.cif')
    if not path.exists():
        with urlopen(record['provenance']['source_url'],timeout=120) as f:raw=f.read(25_000_001)
        if len(raw)>25_000_000:raise ValueError('assembly larger than 25 MB')
        path.write_bytes(raw)
    source_hash=hashlib.sha256(path.read_bytes()).hexdigest()
    assert source_hash==record['provenance']['source_sha256']
    model=next(FastMMCIFParser(QUIET=True).get_structure(record['pdb_id'],str(path)).get_models())
    chains=[atoms(model[id_]) for id_ in record['provenance']['entity_chains']]
    target=next((a for s,a in chains if s==record['target']['sequence']),None)
    binder=next((a for s,a in chains if s==record['binder']['sequence']),None)
    if target is None or binder is None:raise ValueError('selected chain mismatch')
    ta=np.asarray(record['target']['backbone'],dtype=float)[:,1,:]
    ba=np.asarray(record['binder']['backbone'],dtype=float)[:,1,:]
    tm=np.asarray(record['target']['atom_mask'],dtype=bool)[:,1]
    bm=np.asarray(record['binder']['atom_mask'],dtype=bool)[:,1]
    t,b=ta[tm],ba[bm]
    native=cdist(t,b)<=8;interface=native.any(axis=0)
    indices=np.flatnonzero(bm)
    masked=[int(np.flatnonzero(indices==i)[0]) for i in row['masked_positions']]
    assert all(interface[i] for i in masked)
    pivot=b[interface].mean(axis=0);target_patch=t[native.any(axis=1)].mean(axis=0)
    tree=cKDTree(target);native_contacts=contact_count(tree,binder)
    result.update(source_sha256=source_hash,native_heavy_contacts_5a=native_contacts)
    for candidate in row['candidates']:
        rot=rotation(np.asarray(candidate['rotation_axis'],dtype=float),
                     np.deg2rad(candidate['angle_degrees']))
        offset=np.asarray(candidate['translation'],dtype=float)
        moved_heavy=(binder-pivot)@rot.T+pivot+offset
        moved_ca=(b-pivot)@rot.T+pivot+offset
        normal=moved_ca[interface].mean(axis=0)-target_patch
        norm=np.linalg.norm(normal)
        if norm<1e-8:continue
        normal/=norm
        for shift,radial,a,c in offsets(normal):
            result['grid_checks']+=1
            heavy=moved_heavy+shift
            minimum=float(tree.query(heavy,k=1)[0].min())
            if minimum<2.2:continue
            result['clash_free_checks']+=1
            contacts=contact_count(tree,heavy)
            ratio=contacts/max(1,native_contacts)
            if not .7<=ratio<=1.3:continue
            result['heavy_balanced_checks']+=1
            metrics=eligible_ca(t,b,moved_ca+shift,native,masked)
            if metrics is None:continue
            result.update(all_atom_matched=True,trial=candidate['trial'],
                shift={'radial':radial,'tangent_a':a,'tangent_b':c,'vector':shift.tolist()},
                min_heavy_distance=minimum,decoy_heavy_contacts_5a=contacts,
                heavy_contact_ratio=ratio,pose=candidate,**metrics)
            return result
    result['reason']='no candidate survives translation grid and all gates'
    return result

def run(manifest,ca_audit,output):
    doc=json.loads(Path(manifest).read_text());audit=json.loads(Path(ca_audit).read_text())
    assert audit['manifest_sha256']==doc['sha256'] and audit['mode']=='v6'
    lookup={r['example_id']:r for r in audit['rows']}
    assert len(lookup)==len(doc['payload']['records'])==64
    cache=Path('pose_source_cache');cache.mkdir(exist_ok=True)
    rows=[]
    for rec in doc['payload']['records']:
        try:r=one(rec,lookup[rec['example_id']],cache)
        except Exception as ex:r={'example_id':rec['example_id'],'all_atom_matched':False,
                             'reason':'source or parser failure: '+str(ex)[:200]}
        rows.append(r);print(r['example_id'],r['all_atom_matched'],r.get('reason',''),flush=True)
    result={'schema':1,'manifest_sha256':doc['sha256'],
            'ca_audit_sha256':hashlib.sha256(Path(ca_audit).read_bytes()).hexdigest(),
            'model_scores_used_for_selection':False,'mode':'v7 bounded rigid translation',
            'all_atom_matched_count':sum(r['all_atom_matched'] for r in rows),
            'total':len(rows),'rows':rows,
            'thresholds':{'min_heavy_distance':2.2,'heavy_contact_ratio':[.7,1.3],
                          'radial_angstrom':[0,3,.25],'tangent_angstrom':[0,.5,1],
                          'v6_ca_gates_rechecked':True}}
    Path(output).write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
    print('accepted',result['all_atom_matched_count'],len(rows),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('ca_audit');p.add_argument('output')
    a=p.parse_args();run(a.manifest,a.ca_audit,a.output)
