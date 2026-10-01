"""Exploratory coordinate-only, clash-screened rigid pose feasibility.

This is a new protocol after the original V1--V4 feasibility failures. It
never uses sequence labels or model NLL when selecting poses. A CA-only run
screens geometric feasibility; all-atom clashes must be checked before any
pose can be called physically plausible or scored by a model.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist


def rotation(axis, angle):
    a = axis / np.linalg.norm(axis)
    x,y,z = a
    k = np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])
    return np.eye(3) + np.sin(angle)*k + (1-np.cos(angle))*(k@k)


def search(record, masked, *, attempts=512, mode='v5'):
    assert mode in {'v5','v6'}
    ta = np.asarray(record['target']['backbone'], dtype=np.float64)[:,1,:]
    ba = np.asarray(record['binder']['backbone'], dtype=np.float64)[:,1,:]
    tm = np.asarray(record['target']['atom_mask'], dtype=bool)[:,1]
    bm = np.asarray(record['binder']['atom_mask'], dtype=bool)[:,1]
    t,b = ta[tm],ba[bm]
    binder_indices = np.flatnonzero(bm)
    native_dist = cdist(t,b)
    native = native_dist<=8
    native_degree=native.sum(axis=0)
    interface=native_degree>0
    assert len(masked)>0 and all(i in binder_indices for i in masked)
    native_masked = [int(np.flatnonzero(binder_indices==i)[0]) for i in masked]
    assert all(interface[i] for i in native_masked)
    pivot=b[interface].mean(axis=0)
    normal=pivot - t[native.any(axis=1)].mean(axis=0)
    normal/=max(1e-8,np.linalg.norm(normal))
    rng=np.random.default_rng(int(hashlib.sha256(('rigid-pose-'+mode+'|'+record['example_id']).encode()).hexdigest()[:16],16))
    native_distances=native_dist[native]
    native_edges=int(native.sum())
    audit={'example_id':record['example_id'],'native_edges':native_edges,
           'native_interface_receivers':int(interface.sum()),
           'masked_positions':masked,'attempts':attempts,'mode':mode,'ca_matched':False,
           'closest_imbalance':None}
    best=None; candidates=[]
    for trial in range(attempts):
        axis=rng.normal(size=3)
        angle=np.deg2rad(rng.uniform(20,100)) * (-1 if trial%2 else 1)
        rot=rotation(axis,angle)
        tangent=rng.normal(size=3)
        tangent-=normal*np.dot(tangent,normal)
        tangent/=max(1e-8,np.linalg.norm(tangent))
        offset=tangent*rng.uniform(0,3)+normal*rng.uniform(-.5,2.)
        moved=(b-pivot)@rot.T+pivot+offset
        displacement=float(np.sqrt(((moved[interface]-b[interface])**2).sum(axis=1).mean()))
        if displacement<3.5:continue
        distance=cdist(t,moved)
        decoy=distance<=8
        n_edges=int(decoy.sum())
        if not n_edges:continue
        degree=decoy.sum(axis=0)
        fraction=abs(n_edges-native_edges)/native_edges
        receiver_equal=bool(np.array_equal(degree>0,interface))
        receiver_fraction=abs(int((degree>0).sum())-int(interface.sum()))/int(interface.sum())
        mask_equal=all(degree[i]>0 for i in native_masked)
        degree_error=float(abs(degree[native_masked]-native_degree[native_masked]).mean())
        qerr=float(np.max(abs(np.quantile(distance[decoy],np.linspace(0,1,11))-
                             np.quantile(native_distances,np.linspace(0,1,11)))))
        jaccard=float((decoy&native).sum()/(decoy|native).sum())
        ca_min=float(distance.min())
        receiver_gate = receiver_equal if mode=='v5' else (mask_equal and receiver_fraction<=.20)
        imbalance=(not receiver_gate, fraction, degree_error, qerr, jaccard)
        if best is None or imbalance<best:best=imbalance
        if (receiver_gate and mask_equal and fraction<=.20 and
            degree_error<=1.0 and qerr<=1.5 and jaccard<=.5 and ca_min>=4.0):
            candidate=dict(trial=trial,rotation_axis=(axis/np.linalg.norm(axis)).tolist(),
                 angle_degrees=float(np.rad2deg(angle)),translation=offset.tolist(),
                 interface_rmsd=displacement,decoy_edges=n_edges,
                 edge_fraction_error=fraction,masked_mean_degree_error=degree_error,
                 receiver_mask_equal=receiver_equal,receiver_count_fraction_error=receiver_fraction,
                 distance_quantile_error=qerr,contact_jaccard=jaccard,min_ca_distance=ca_min,
                 all_atom_clash_checked=False)
            candidates.append(candidate)
            if len(candidates)>=8:break
    if candidates:
        audit.update(ca_matched=True,**candidates[0])
    audit['candidates']=candidates
    audit['closest_imbalance']=best
    return audit


def run(manifest, scores, output, mode='v5'):
    d=json.loads(Path(manifest).read_text())
    s=json.loads(Path(scores).read_text())
    assert d['sha256']==s['independent_manifest_sha256']
    masks={r['example_id']:r['positions'] for r in s['baseline']['rows']}
    assert len(masks)==64
    rows=[search(r,masks[r['example_id']],mode=mode) for r in d['payload']['records']]
    result={'schema':1,'manifest_sha256':d['sha256'],'model_scores_used_for_selection':False,
       'all_atom_clash_checked':False,'mode':mode,'ca_matched_count':sum(r['ca_matched'] for r in rows),
       'total':len(rows),'criteria':{'rigid_binder_rmsd_min':3.5,'max_edge_fraction_error':.2,
         'same_full_receiver_interface':mode=='v5','max_receiver_count_fraction_error':(.0 if mode=='v5' else .2),
         'masked_receivers_remain_interface':True,'max_masked_receiver_mean_degree_error':1.,
         'max_distance_quantile_error':1.5,'max_contact_jaccard':.5,
         'min_interchain_ca_distance':4.,'attempts':512},'rows':rows}
    Path(output).write_text(json.dumps(result,sort_keys=True,separators=(',',':'))+'\n')
    print(result['ca_matched_count'],result['total'])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('scores');p.add_argument('output')
    p.add_argument('--mode',choices=['v5','v6'],default='v5')
    a=p.parse_args();run(a.manifest,a.scores,a.output,a.mode)
