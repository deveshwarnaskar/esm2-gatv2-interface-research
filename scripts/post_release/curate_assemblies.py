"""Freeze a family-separated post-release confirmation set using assembly coordinates.

Data selection is independent of any model score. Only X-ray biological assembly
1 is used. No original validation/final complex is scored or used for tuning.
"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen
import numpy as np
from Bio.PDB import FastMMCIFParser
from Bio.Data.PDBData import protein_letters_3to1
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path('independent_sources'); CACHED=ROOT/'assemblies'; CACHED.mkdir(exist_ok=True)
AA=set('ACDEFGHIKLMNPQRSTVWY')
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)
def sha(x):return hashlib.sha256(canonical(x).encode()).hexdigest()
screen=json.load(open(ROOT/'screened_families.json'))
assert sha({k:v for k,v in screen.items() if k!='sha256'})==screen['sha256']
history=json.load(open(ROOT/'historical_exclusion_catalog.json'))
assert history['sha256']==screen['historical_catalog_sha256']
historical_sequences=sorted({s for r in history['records'] for s in r['sequences']})
historical_pdbs={r['pdb_id'].upper() for r in history['records']}
aligner=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def homolog(a,b):
    if a==b:return True
    if min(len(a),len(b))/max(len(a),len(b))<.8:return False
    alignment=next(iter(aligner.align(a,b)),None)
    if alignment is None:return False
    aligned=matches=0
    for (a0,a1),(b0,b1) in zip(*alignment.aligned):
        aligned+=a1-a0;matches+=sum(x==y for x,y in zip(a[a0:a1],b[b0:b1]))
    return bool(aligned and aligned/len(a)>=.8 and aligned/len(b)>=.8 and matches/aligned>=.3)

def fetch(e):
    id_=e['id'];path=CACHED/(id_+'-assembly1.cif')
    url=f'https://files.rcsb.org/download/{id_}-assembly1.cif'
    if not path.exists():
        try:
            with urlopen(url,timeout=45) as r: b=r.read(20_000_001)
            if len(b)>20_000_000:raise ValueError('assembly larger than 20 MB')
            tmp=path.with_suffix('.part');tmp.write_bytes(b);tmp.replace(path)
        except HTTPError as ex:
            if ex.code in (404,410):return None,'missing assembly'
            raise
    return path,None

def chain_data(chain):
    residues=[];altloc_atoms=0;max_altloc_spread=0.0
    for res in chain:
        if res.id[0]!=' ':continue
        if res.is_disordered()==2 or res.resname not in protein_letters_3to1:
            raise ValueError('noncanonical or alternate residue identity')
        residues.append(res)
    seq=''.join(protein_letters_3to1[r.resname] for r in residues)
    if not 30<=len(seq)<=256 or set(seq)-AA:raise ValueError('observed chain length/canonical')
    xyz=np.zeros((len(seq),3,3),dtype=np.float32);valid=np.zeros((len(seq),3),dtype=bool)
    residue_ids=[]
    for i,r in enumerate(residues):
        residue_ids.append([r.id[1],r.id[2].strip()])
        for j,atom in enumerate(('N','CA','C')):
            if atom in r:
                item=r[atom]
                if item.is_disordered():
                    # Bio.PDB selects the highest-occupancy atom. Only accept
                    # alternatives with very similar backbone coordinates;
                    # a tie with distinct positions is unresolved ambiguity.
                    choices=list(item.child_dict.values())
                    if any(a.occupancy is None for a in choices):
                        raise ValueError('alternate occupancy missing')
                    selected=item.selected_child
                    if selected.occupancy<max(a.occupancy for a in choices):
                        raise ValueError('alternate selection not maximum occupancy')
                    spread=max(float(np.linalg.norm(selected.coord-a.coord)) for a in choices)
                    tied=[a for a in choices if a is not selected and a.occupancy==selected.occupancy]
                    if spread>1.0 or any(np.linalg.norm(selected.coord-a.coord)>.2 for a in tied):
                        raise ValueError('ambiguous alternate backbone geometry')
                    altloc_atoms+=1;max_altloc_spread=max(max_altloc_spread,spread)
                xyz[i,j]=item.coord;valid[i,j]=True
    if len(set(map(tuple,residue_ids)))!=len(seq):raise ValueError('duplicate residue IDs')
    return {'sequence':seq,'residue_ids':residue_ids,'backbone':xyz,'atom_mask':valid,
            'sequence_scope':'observed_polymer','_alternate_backbone_atoms':altloc_atoms,
            '_max_altloc_spread_angstrom':max_altloc_spread}

def subsequence(observed,full):
    it=iter(full)
    return all(any(c==x for x in it) for c in observed)

def coordinate_pair(e,path):
    models=list(FastMMCIFParser(QUIET=True).get_structure(e['id'],str(path)).get_models())
    if len(models)!=1:raise ValueError('ambiguous models')
    groups=[]
    for i,ids in enumerate(e['auth_asym_ids']):
        choices=[]
        for id_ in ids:
            if id_ not in models[0]:continue
            try: d=chain_data(models[0][id_])
            except ValueError:continue
            if not subsequence(d['sequence'],e['sequences'][i]):continue
            choices.append((id_,d))
        if not choices:raise ValueError('no canonical mapped chain for entity')
        groups.append(choices)
    possible=[]
    for id_a,a in groups[0]:
        for id_b,b in groups[1]:
            if id_a==id_b or len(a['sequence'])+len(b['sequence'])>384:continue
            ca_a=a['backbone'][a['atom_mask'][:,1],1];ca_b=b['backbone'][b['atom_mask'][:,1],1]
            if not len(ca_a) or not len(ca_b):continue
            contact=np.linalg.norm(ca_a[:,None]-ca_b[None],axis=-1)<=8
            if not contact.any():continue
            # Choose longer chain as target, shorter as binder; tie by chain ID.
            target,binder=(a,b) if (len(a['sequence'])>len(b['sequence']) or
                                  (len(a['sequence'])==len(b['sequence']) and id_a<id_b)) else (b,a)
            n_binder=int(contact.any(axis=1 if binder is a else 0).sum())
            if n_binder<5:continue
            possible.append((int(contact.sum()),id_a,id_b,target,binder,n_binder))
    if not possible:raise ValueError('no interface with five binder CA residues')
    # Deterministic member of the biological assembly; high contact count is
    # coordinate-only selection, fixed before any model evaluation.
    possible.sort(key=lambda z:(-z[0],z[1],z[2]))
    edges,id_a,id_b,target,binder,n_binder=possible[0]
    return (target,binder,{'entity_chains':[id_a,id_b],
                           'ca_edges':edges,'binder_interface_ca_residues':n_binder})

def encode(chain):
    return {k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in chain.items()
            if not k.startswith('_')}

target_count=64
accepted=[];rejected=[]
representatives=screen['representatives']
for start in range(0,len(representatives),12):
    if len(accepted)>=target_count:break
    chunk=representatives[start:start+12]
    with ThreadPoolExecutor(max_workers=4) as pool:
        paths=list(pool.map(fetch,chunk))
    for e,(path,error) in zip(chunk,paths):
        if len(accepted)>=target_count:break
        id_=e['id']
        if error:rejected.append({'id':id_,'reason':error});continue
        if id_ in historical_pdbs:rejected.append({'id':id_,'reason':'historical PDB'});continue
        try:
            target,binder,details=coordinate_pair(e,path)
            details.update(alternate_backbone_atoms=[target['_alternate_backbone_atoms'],
                                                     binder['_alternate_backbone_atoms']],
                           max_altloc_spread_angstrom=max(target['_max_altloc_spread_angstrom'],
                                                            binder['_max_altloc_spread_angstrom']))
            seqs=(target['sequence'],binder['sequence'])
            if homolog(*seqs):raise ValueError('observed partners homologous')
            if any(homolog(s,old) for s in seqs for old in historical_sequences):
                raise ValueError('observed chain homologous to historical')
            if any(homolog(s,previous) for s in seqs for r in accepted for previous in
                   (r['target']['sequence'],r['binder']['sequence'])):
                raise ValueError('observed chain homologous to accepted family')
            raw_sha=hashlib.sha256(path.read_bytes()).hexdigest()
            accepted.append({'example_id':'rcsb_'+id_,'pdb_id':id_,'split':'val',
                'cluster_id':'rcsb_family_'+e['family_id'],
                'target':encode(target),'binder':encode(binder),
                'source_hashes':[raw_sha,raw_sha],
                'homology_groups':['rcsb_'+sha(['observed',seqs[0]])[:20],
                                   'rcsb_'+sha(['observed',seqs[1]])[:20]],
                'provenance':{'dataset':'RCSB PDB post-PINDER release',
                    'diagnostic_component':e['family_id'],
                    'source_url':f'https://files.rcsb.org/download/{id_}-assembly1.cif',
                    'source_sha256':raw_sha,'release_date':e['release_date'],
                    'resolution':e['resolution'],**details}})
        except Exception as ex:
            rejected.append({'id':id_,'reason':str(ex)[:180]})
    print('coordinate screen',start+len(chunk),'accepted',len(accepted),'rejected',len(rejected),flush=True)

payload={'schema_version':1,'metadata':{'purpose':'post-release family-separated independent confirmation',
    'source_catalog_sha256':screen['source_catalog_sha256'],
    'screened_families_sha256':screen['sha256'],
    'historical_catalog_sha256':history['sha256'],
    'original_validation_or_final_scored':False,
    'mask_seed':49317,'mask_fraction':.15,'cutoff_angstrom':8,
    'target_assignment':'longer observed chain, tie by chain identifier',
    'candidate_count':len(representatives),'requested':target_count,
    'rejected':rejected},'records':sorted(accepted,key=lambda x:x['example_id'])}
manifest={'payload':payload,'sha256':sha(payload)}
(ROOT/'independent_manifest.json').write_text(canonical(manifest)+'\n')
audit={'screened_families_sha256':screen['sha256'],'manifest_sha256':manifest['sha256'],
       'requested':target_count,'accepted':len(accepted),'rejections':rejected,
       'accepted_ids':[r['example_id'] for r in accepted]}
(ROOT/'structure_audit.json').write_text(canonical(audit)+'\n')
print('locked',len(accepted),manifest['sha256'],flush=True)
if len(accepted)<target_count:raise RuntimeError('Insufficient coordinate-validated independent families')
