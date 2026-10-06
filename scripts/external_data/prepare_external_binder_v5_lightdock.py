#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib, json, math, urllib.request
from pathlib import Path
from collections import OrderedDict

import numpy as np

ROOT=Path('/home/dev/esm2-gatv2-interface-research')
FAM=ROOT/'results/external_binder_family_screen_v5_20261006/manifest.json'
V3=ROOT/'results/external_binder_source_v3_20261006/source_inventory.json'
V4=ROOT/'results/external_binder_source_v4_20261006/source_inventory.json'
V5=ROOT/'results/external_binder_source_v5_inventory_20261006/source_inventory.json'
HASHES={
    FAM:'1700ebebf3b6fc87459cddd9ae0ecfb2b4066d0fccfdabe1338f52ebceee639e',
    V3:'550102f300a941eaf0778cae289c9887dc13cbb16675d3ef463d0cea1513237c',
    V4:'92c3806e558b6f4ec9746c629fd31610849f1c99b1b815400ad7357bd3399800',
    V5:'6f44f7e8505eec639e0dddbadf370b4eae40d3ef4503d670c16934adf7b5dadb',
}
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
BACKBONE=('N','CA','C','O')
TARGET_IDS='ABCDEFGHIJKLMNOPQRSTUVWXYZ'

def sha_file(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def check_hashes():
    for p,h in HASHES.items():
        got=sha_file(p)
        if got!=h: raise ValueError(f'checksum changed {p}: {got}')

def fetch_pdb(pdb, out):
    u=f'https://files.rcsb.org/download/{pdb.upper()}.pdb'
    req=urllib.request.Request(u,headers={'User-Agent':'esm2-gatv2-interface-research-score-blind-audit/1.0'})
    with urllib.request.urlopen(req,timeout=60) as h: raw=h.read()
    out.write_bytes(raw)
    return u, hashlib.sha256(raw).hexdigest()

def parse(path):
    chains={}
    for line in path.read_text(errors='replace').splitlines():
        if not line.startswith('ATOM  ') or line[16] not in (' ','A'): continue
        resn=line[17:20].strip().upper(); aa=AA3.get(resn)
        if not aa: continue
        chain=line[21].strip() or '_'; rid=(int(line[22:26]),line[26].strip())
        atom=line[12:16].strip()
        if atom.startswith('H'): continue
        try: xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])],dtype=float)
        except ValueError: continue
        r=chains.setdefault(chain,OrderedDict()).setdefault(rid,{'aa':aa,'resn':resn,'atoms':OrderedDict()})
        if r['aa']!=aa: raise ValueError(f'inconsistent residue {chain}:{rid}')
        r['atoms'].setdefault(atom,xyz)
    return chains

def seq(chain): return ''.join(r['aa'] for r in chain.values())
def complete(chain): return all(all(a in r['atoms'] for a in BACKBONE) for r in chain.values())
def heavy_coords(res): return np.asarray(list(res['atoms'].values()),dtype=float)
def atom_pair_count(a,b,cut):
    c2=cut*cut; n=0
    for ra in a.values():
        x=heavy_coords(ra)
        for rb in b.values():
            y=heavy_coords(rb); n+=int(np.count_nonzero(np.sum((x[:,None,:]-y[None,:,:])**2,axis=2)<=c2))
    return n

def residue_pair_count(a,b,cut):
    c2=cut*cut;n=0
    for ra in a.values():
        x=heavy_coords(ra)
        for rb in b.values():
            y=heavy_coords(rb)
            if np.any(np.sum((x[:,None,:]-y[None,:,:])**2,axis=2)<=c2): n+=1
    return n

def ca_edges(a,b,cut=8.0):
    rows=[]
    for ia,(ka,ra) in enumerate(a.items()):
        xa=ra['atoms'].get('CA')
        if xa is None: continue
        for ib,(kb,rb) in enumerate(b.items()):
            xb=rb['atoms'].get('CA')
            if xb is not None and float(np.linalg.norm(xa-xb))<=cut: rows.append((ia,ib,ka,kb))
    return rows

def write_chains(chains, mapping, path):
    lines=[];serial=1
    for src,dst in mapping:
        for i,(rid,res) in enumerate(chains[src].items(),1):
            for atom,xyz in res['atoms'].items():
                element=('C' if atom=='CA' else atom[0]).upper()
                lines.append(f'ATOM  {serial:5d} {atom:>4s} {res["resn"]:>3s} {dst}{i:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{1.0:6.2f}{0.0:6.2f}          {element:>2s}\n')
                serial+=1
        lines.append('TER\n')
    lines.append('END\n'); path.write_text(''.join(lines))
    return hashlib.sha256(path.read_bytes()).hexdigest()

def source_lookup(pdb):
    p=pdb.lower()
    for f in (V5,V4,V3):
        d=json.load(open(f))
        for r in d['records']:
            if str(r.get('pdb_id','')).lower()==p: return f,r
    raise KeyError(pdb)

def frozen_record(pdb):
    d=json.load(open(FAM)); p=pdb.lower()
    reps=[]
    for c in d['clean_union_components']:
        ids=sorted(m['pdb_id'].lower() for m in c['members'])
        reps.append(ids[0])
        if ids[0]==p:
            return c,next(m for m in c['members'] if m['pdb_id'].lower()==p),sorted(reps)
    raise ValueError(f'{pdb} is not a frozen family representative')

def choose_v5_targets(source, chains):
    binder=source['selected_binder_chain']
    chosen=[]; evidence=[]
    for ent in source['target_entities']:
        opts=[]
        for ch in ent.get('auth_asym_ids') or []:
            if ch in chains:
                n=atom_pair_count(chains[binder],chains[ch],5.0)
                opts.append((n,ch))
        opts.sort(key=lambda x:(-x[0],x[1]))
        if opts and opts[0][0]>0:
            chosen.append(opts[0][1]); evidence.append({'entity_id':ent['entity_id'],'chain':opts[0][1],'heavy_atom_pairs_le_5A':opts[0][0]})
    if not chosen: raise ValueError('no contacting target entity copy')
    return chosen,evidence

def main():
    a=argparse.ArgumentParser();a.add_argument('--pdb-id',required=True);a.add_argument('--output',required=True);args=a.parse_args()
    check_hashes(); pdb=args.pdb_id.lower(); out=Path(args.output); out.mkdir(parents=True,exist_ok=False)
    comp,frozen,_=frozen_record(pdb); srcfile,source=source_lookup(pdb)
    rawpath=out/'source.pdb'; url,rawsha=fetch_pdb(pdb,rawpath)
    if rawsha!=source['pdb_sha256']: raise ValueError(f'RCSB byte hash mismatch {rawsha} != {source["pdb_sha256"]}')
    chains=parse(rawpath)
    binder=(source.get('selected_binder_chain') or source.get('binder_chain'))
    if binder not in chains: raise ValueError('binder chain absent')
    if srcfile==V5:
        target_chains,target_evidence=choose_v5_targets(source,chains)
    else:
        target_chains=[x['chain'] for x in source['target_chains']];target_evidence=[{'chain':x} for x in target_chains]
    if binder in target_chains or any(c not in chains for c in target_chains): raise ValueError('bad chain mapping')
    if not complete(chains[binder]) or not all(complete(chains[c]) for c in target_chains): raise ValueError('incomplete N/CA/C/O')
    # Docking chain map is deterministic and avoids source-chain collisions.
    tmap=[(c,TARGET_IDS[i]) for i,c in enumerate(target_chains)]; bmap=[(binder,'L')]
    tsha=write_chains(chains,tmap,out/'target.pdb'); bsha=write_chains(chains,bmap,out/'binder.pdb')
    tstd=parse(out/'target.pdb'); bstd=parse(out/'binder.pdb')['L']
    target_keys=[]; target_res=[]
    for ch in [x[1] for x in tmap]:
        for rid,res in tstd[ch].items(): target_keys.append((ch,rid));target_res.append(res)
    # native design positions: both CA <=8 A and any heavy atom <=5 A
    design=[]; native_sets={}; native_ca_edges=0
    target_ca=[]
    for j,(key,r) in enumerate(zip(target_keys,target_res)):
        target_ca.append((j,key,r['atoms']['CA']))
    for i,(rid,br) in enumerate(bstd.items(),1):
        ca_hits=[]; heavy_hits=[]
        for j,key,tca in target_ca:
            if np.linalg.norm(br['atoms']['CA']-tca)<=8.0: ca_hits.append(key);native_ca_edges+=1
        for key,tr in zip(target_keys,target_res):
            if np.any(np.sum((heavy_coords(br)[:,None,:]-heavy_coords(tr)[None,:,:])**2,axis=2)<=25.0): heavy_hits.append(key)
        if ca_hits and heavy_hits:
            design.append(i);native_sets[str(i)]={'ca_target_residues':[[k[0],k[1][0],k[1][1]] for k in ca_hits],'heavy_target_residues':[[k[0],k[1][0],k[1][1]] for k in heavy_hits]}
    if not design: raise ValueError('no native design positions')
    # Native edge counts and residue-pair burden.
    total_ca=0; tdegree={}; bdegree={}
    for tch in tstd:
        for ia,ib,ka,kb in ca_edges(tstd[tch],bstd,8.0):
            total_ca+=1;tdegree[(tch,ia)]=tdegree.get((tch,ia),0)+1;bdegree[ib]=bdegree.get(ib,0)+1
    heavy_pairs=sum(residue_pair_count(bstd,tstd[tch],5.0) for tch in tstd)
    tidx=sorted(tdegree,key=lambda k:(-tdegree[k],k[0],k[1]))[:3];bidx=sorted(bdegree,key=lambda k:(-bdegree[k],k))[:3]
    t_rest=[]
    for ch,i in tidx:
        res=list(tstd[ch].values())[i];t_rest.append(f'R {ch}.{res["resn"]}.{i+1}')
    bvals=list(bstd.values());b_rest=[f'L L.{bvals[i]["resn"]}.{i+1}' for i in bidx]
    restraints=t_rest+b_rest;(out/'restraints.list').write_text('\n'.join(restraints)+'\n')
    meta={'schema_version':1,'status':'PREPARED_BEFORE_DOCKING','score_blind':True,'model_outputs_read':False,'novelty_claim':'NONE','pdb_id':pdb,'family_id':comp['family_id'],'representative_rule':'lexicographically_smallest_PDB_within_clean_family','source_inventory':str(srcfile.relative_to(ROOT)),'source_url':url,'source_pdb_sha256':rawsha,'source_binder_chain':binder,'source_target_chains':target_chains,'target_selection_evidence':target_evidence,'docking_chain_map':{'target':tmap,'binder':bmap},'target_pdb_sha256':tsha,'binder_pdb_sha256':bsha,'design_positions_1based':design,'native_contact_sets':native_sets,'native_ca_edges_8A':total_ca,'native_heavy_residue_pairs_5A':heavy_pairs,'restraints':restraints,'lightdock':{'version':'1.0.0rc2','swarms':10,'glowworms_per_swarm':30,'steps':20,'scoring':'fastdfire','seed':49317,'cpu_cores':2,'audit_swarm':0,'audit_pose_count':30},'gate':{'ca_contact_retention_fraction':1.0,'ca_edge_ratio_min':0.5,'ca_edge_ratio_max':2.0,'heavy_contact_retention_fraction_min':0.8,'heavy_residue_pair_ratio_min':0.5,'heavy_residue_pair_ratio_max':2.0,'severe_clash_distance_A':2.2,'binder_pose_rmsd_min_A':4.0,'changed_contact_set_fraction_min':0.5}}
    (out/'metadata.json').write_text(json.dumps(meta,sort_keys=True,indent=2)+'\n')
    print(json.dumps({'pdb_id':pdb,'family_id':comp['family_id'],'target_chains':target_chains,'binder_chain':binder,'design_positions':len(design),'native_ca_edges':total_ca,'native_heavy_residue_pairs':heavy_pairs,'restraints':restraints},sort_keys=True))
if __name__=='__main__':main()
