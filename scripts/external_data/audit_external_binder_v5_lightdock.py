#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib, json, math, re
from collections import OrderedDict
from pathlib import Path
import numpy as np

AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
BACKBONE=('N','CA','C','O')

def parse(path):
    chains={}
    for line in Path(path).read_text(errors='replace').splitlines():
        if not line.startswith('ATOM  ') or line[16] not in (' ','A'): continue
        resn=line[17:20].strip().upper(); aa=AA3.get(resn)
        if not aa: continue
        ch=line[21].strip() or '_'; rid=(int(line[22:26]),line[26].strip()); atom=line[12:16].strip()
        if atom.startswith('H'): continue
        try: xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])],dtype=float)
        except ValueError: continue
        r=chains.setdefault(ch,OrderedDict()).setdefault(rid,{'aa':aa,'resn':resn,'atoms':OrderedDict()})
        if r['aa']!=aa: raise ValueError(f'inconsistent residue {ch}:{rid}')
        r['atoms'].setdefault(atom,xyz)
    if not chains: raise ValueError(f'no protein atoms in {path}')
    return chains

def seq(c): return ''.join(r['aa'] for r in c.values())
def complete(c): return all(all(a in r['atoms'] for a in BACKBONE) for r in c.values())
def ca(c): return np.asarray([r['atoms']['CA'] for r in c.values()],dtype=float)
def heavy(res): return np.asarray(list(res['atoms'].values()),dtype=float)
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def align(moving,fixed):
    if moving.shape!=fixed.shape or len(moving)<3: raise ValueError('alignment shape mismatch')
    a=moving.mean(0);b=fixed.mean(0);u,_,vt=np.linalg.svd((moving-a).T@(fixed-b));fix=np.eye(3);fix[-1,-1]=np.linalg.det(u@vt);r=u@fix@vt;t=b-a@r
    rms=float(np.sqrt(np.mean(np.sum((moving@r+t-fixed)**2,axis=1))))
    return r,t,rms

def transform_chain(c,r,t):
    out=OrderedDict()
    for rid,res in c.items():
        out[rid]={'aa':res['aa'],'resn':res['resn'],'atoms':OrderedDict((a,x@r+t) for a,x in res['atoms'].items())}
    return out

def map_by_sequence(native,generated,preferred_ids=()):
    used=set();mapping=[]
    for nch,nc in native.items():
        s=seq(nc); cand=[g for g,gc in generated.items() if g not in used and seq(gc)==s]
        if nch in cand: pick=nch
        elif cand: pick=sorted(cand)[0]
        else: raise ValueError(f'no generated chain for native {nch} length {len(s)}')
        used.add(pick);mapping.append((nch,pick))
    return mapping

def target_rows(chains):
    rows=[]
    for ch,c in chains.items():
        for i,(rid,res) in enumerate(c.items(),1): rows.append(((ch,i),rid,res))
    return rows

def ca_contact_set(bres,trows,cut=8.0):
    x=bres['atoms']['CA']; return {(ch,i) for (ch,i),rid,r in trows if np.linalg.norm(x-r['atoms']['CA'])<=cut}
def heavy_contact_set(bres,trows,cut=5.0):
    c2=cut*cut; out=set();x=heavy(bres)
    for (ch,i),rid,r in trows:
        y=heavy(r)
        if np.any(np.sum((x[:,None,:]-y[None,:,:])**2,axis=2)<=c2):out.add((ch,i))
    return out

def total_ca_edges(binder,trows,cut=8.0):
    return sum(len(ca_contact_set(r,trows,cut)) for r in binder.values())
def total_heavy_residue_pairs(binder,trows,cut=5.0):
    return sum(len(heavy_contact_set(r,trows,cut)) for r in binder.values())
def clash_count(binder,trows,cut=2.2):
    c2=cut*cut;n=0
    t_atoms=np.asarray([x for _,_,r in trows for x in r['atoms'].values()],dtype=float)
    for br in binder.values():
        b=heavy(br)
        n+=int(np.count_nonzero(np.sum((b[:,None,:]-t_atoms[None,:,:])**2,axis=2)<c2))
    return n

def serial(path):
    m=re.search(r'lightdock_(\d+)\.pdb$',Path(path).name)
    return int(m.group(1)) if m else 10**9

def audit(root,outpath):
    root=Path(root);meta=json.loads((root/'metadata.json').read_text())
    native_t=parse(root/'target.pdb');native_b_all=parse(root/'binder.pdb')
    if set(native_b_all)!={'L'}:raise ValueError('native binder must be L')
    native_b=native_b_all['L'];trows=target_rows(native_t); design=meta['design_positions_1based']
    if not complete(native_b) or not all(complete(c) for c in native_t.values()):raise ValueError('native incomplete')
    native_t_ca=np.concatenate([ca(c) for c in native_t.values()]);native_b_ca=ca(native_b)
    native_ca=total_ca_edges(native_b,trows,8.0);native_heavy=total_heavy_residue_pairs(native_b,trows,5.0)
    if native_ca!=meta['native_ca_edges_8A'] or native_heavy!=meta['native_heavy_residue_pairs_5A']:raise ValueError('native metrics changed')
    native_sets={i:ca_contact_set(list(native_b.values())[i-1],trows,8.0) for i in design}
    paths=sorted((root/'swarm_0').glob('lightdock_*.pdb'),key=serial)
    rows=[]
    for p in paths:
        row={'file':p.name,'serial':serial(p),'sha256':sha(p),'eligible':False}
        try:
            g=parse(p); bmatches=[ch for ch,c in g.items() if seq(c)==seq(native_b)]
            if len(bmatches)!=1:raise ValueError(f'binder sequence mapping count {len(bmatches)}')
            gb=g[bmatches[0]]
            gt_candidates=OrderedDict((ch,c) for ch,c in g.items() if ch!=bmatches[0])
            tmap=map_by_sequence(native_t,gt_candidates)
            gt=OrderedDict((nch,gt_candidates[gch]) for nch,gch in tmap)
            if not complete(gb) or not all(complete(c) for c in gt.values()):raise ValueError('generated incomplete N/CA/C/O')
            if len(gb)!=len(native_b) or [r['aa'] for r in gb.values()]!=[r['aa'] for r in native_b.values()]:raise ValueError('binder residue identity/order changed')
            for ch in native_t:
                if len(gt[ch])!=len(native_t[ch]) or [r['aa'] for r in gt[ch].values()]!=[r['aa'] for r in native_t[ch].values()]:raise ValueError(f'target residue identity/order changed {ch}')
            gt_ca=np.concatenate([ca(gt[ch]) for ch in native_t]);rt,tt,trms=align(gt_ca,native_t_ca)
            _,_,brms_internal=align(ca(gb),native_b_ca)
            moved_b=transform_chain(gb,rt,tt)
            pose_rms=float(np.sqrt(np.mean(np.sum((ca(moved_b)-native_b_ca)**2,axis=1))))
            moved_trows=trows  # fixed native target after target alignment
            ca_edges=total_ca_edges(moved_b,moved_trows,8.0);heavy_pairs=total_heavy_residue_pairs(moved_b,moved_trows,5.0)
            ca_ratio=ca_edges/max(1,native_ca);heavy_ratio=heavy_pairs/max(1,native_heavy)
            ca_ret=0;heavy_ret=0;changed=0;per=[]
            bvals=list(moved_b.values())
            for i in design:
                cset=ca_contact_set(bvals[i-1],moved_trows,8.0);hset=heavy_contact_set(bvals[i-1],moved_trows,5.0)
                ca_ret+=bool(cset);heavy_ret+=bool(hset);changed+=cset!=native_sets[i]
                per.append({'design_position':i,'ca_contacts':sorted([list(x) for x in cset]),'heavy_contacts':sorted([list(x) for x in hset]),'native_ca_contacts':sorted([list(x) for x in native_sets[i]])})
            clash=clash_count(moved_b,moved_trows,2.2);ca_frac=ca_ret/len(design);heavy_frac=heavy_ret/len(design);changed_frac=changed/len(design)
            row.update(target_internal_ca_rmsd_A=trms,binder_internal_ca_rmsd_A=brms_internal,binder_pose_ca_rmsd_A=pose_rms,ca_edges_8A=ca_edges,ca_edge_ratio=ca_ratio,heavy_residue_pairs_5A=heavy_pairs,heavy_residue_pair_ratio=heavy_ratio,ca_contact_retention_fraction=ca_frac,heavy_contact_retention_fraction=heavy_frac,severe_clash_atom_pairs_below_2p2A=clash,changed_ca_contact_set_fraction=changed_frac,per_design_position=per)
            reasons=[]
            if trms>0.5:reasons.append('target_internal_rmsd')
            if brms_internal>0.5:reasons.append('binder_internal_rmsd')
            if ca_frac<1.0:reasons.append('ca_contact_retention')
            if not 0.5<=ca_ratio<=2.0:reasons.append('ca_interface_burden')
            if heavy_frac<0.8:reasons.append('heavy_contact_retention')
            if not 0.5<=heavy_ratio<=2.0:reasons.append('heavy_interface_burden')
            if clash!=0:reasons.append('severe_clash')
            if pose_rms<4.0:reasons.append('pose_not_distinct')
            if changed_frac<0.5:reasons.append('contact_set_not_changed')
            row['reasons']=reasons;row['eligible']=not reasons
        except Exception as e:row['reasons']=[f'exception:{str(e)[:180]}']
        rows.append(row)
    eligible=[r for r in rows if r['eligible']];primary=min(eligible,key=lambda r:r['serial']) if eligible else None
    # Null G0 check: translate binder 50 A target-centroid -> binder-centroid.
    tv=native_t_ca.mean(0);bv=native_b_ca.mean(0);v=bv-tv;v=v/(np.linalg.norm(v)+1e-12)*50.0
    g0=OrderedDict((rid,{'aa':r['aa'],'resn':r['resn'],'atoms':OrderedDict((a,x+v) for a,x in r['atoms'].items())}) for rid,r in native_b.items())
    g0_contact=sum(bool(ca_contact_set(list(g0.values())[i-1],trows,8.0)) for i in design)
    result={'schema_version':1,'status':'POSE_GATE_PASS' if primary else 'POSE_GATE_FAIL','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','pdb_id':meta['pdb_id'],'family_id':meta['family_id'],'metadata_sha256':sha(root/'metadata.json'),'candidate_count':len(rows),'eligible_count':len(eligible),'primary_pose_file':primary['file'] if primary else None,'primary_pose_serial':primary['serial'] if primary else None,'g0_contacted_design_positions':g0_contact,'native_design_positions':len(design),'native_ca_edges_8A':native_ca,'native_heavy_residue_pairs_5A':native_heavy,'rows':rows}
    Path(outpath).write_text(json.dumps(result,sort_keys=True,indent=2)+'\n');print(json.dumps({k:result[k] for k in ['pdb_id','family_id','candidate_count','eligible_count','primary_pose_file','g0_contacted_design_positions']},sort_keys=True))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('output');a=p.parse_args();audit(a.root,a.output)
