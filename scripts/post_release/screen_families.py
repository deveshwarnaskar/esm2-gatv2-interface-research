"""Sequence-family screen for the post-release RCSB two-entity catalog.

All comparisons involving a new chain are performed; historical chains serve
only as exclusion anchors. Never score a model in this script.
"""
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
from Bio.Align import PairwiseAligner, substitution_matrices

ROOT=Path('independent_sources')
AA=set('ACDEFGHIKLMNPQRSTVWY')
NEW_SHA='8f2709e2656ce7fe4ce16cedff95ff056ae0b2460b463d91540a20fdcc996dcc'
OLD_SHA='507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5'

def canonical(x): return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)
def sha(x): return hashlib.sha256(canonical(x).encode()).hexdigest()

catalog=json.loads((ROOT/'rcsb_catalog.json').read_text())
assert hashlib.sha256(canonical(catalog).encode()).hexdigest()==NEW_SHA
history=json.loads((ROOT/'historical_exclusion_catalog.json').read_text())
assert history['sha256']==OLD_SHA
assert sha({k:v for k,v in history.items() if k!='sha256'})==OLD_SHA

eligible=[]; reasons=Counter()
for e in catalog['entries']:
    if not e or len(e['polymer_entities'])!=2:
        reasons['missing_or_not_two_entities']+=1;continue
    seqs=[x['entity_poly']['pdbx_seq_one_letter_code_can'] for x in e['polymer_entities']]
    if not all(set(s)<=AA for s in seqs): reasons['noncanonical_sequence']+=1;continue
    if not all(30<=len(s)<=256 for s in seqs) or sum(map(len,seqs))>384:
        reasons['length']+=1;continue
    eligible.append({'id':e['rcsb_id'],'release_date':e['rcsb_accession_info']['initial_release_date'],
                     'resolution':e['rcsb_entry_info']['resolution_combined'][0],
                     'sequences':seqs,'entity_ids':[x['rcsb_polymer_entity_container_identifiers']['entity_id'] for x in e['polymer_entities']],
                     'auth_asym_ids':[x['rcsb_polymer_entity_container_identifiers']['auth_asym_ids'] for x in e['polymer_entities']]})
old_sequences=sorted({s for r in history['records'] for s in r['sequences']})
new_sequences=sorted({s for e in eligible for s in e['sequences']})
all_sequences=old_sequences+[s for s in new_sequences if s not in set(old_sequences)]
lookup={s:i for i,s in enumerate(all_sequences)}
parents=list(range(len(all_sequences)))
def find(i):
    while i!=parents[i]: parents[i]=parents[parents[i]];i=parents[i]
    return i

aligner=PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def homolog(a,b):
    if a==b:return True
    if min(len(a),len(b))/max(len(a),len(b))<.80:return False
    alignment=next(iter(aligner.align(a,b)),None)
    if alignment is None:return False
    aligned=matches=0
    for (a0,a1),(b0,b1) in zip(*alignment.aligned):
        aligned+=a1-a0
        matches+=sum(x==y for x,y in zip(a[a0:a1],b[b0:b1]))
    return aligned/len(a)>=.8 and aligned/len(b)>=.8 and matches/aligned>=.30 if aligned else False

total=0
for n,a in enumerate(new_sequences):
    i=lookup[a]
    for j,b in enumerate(all_sequences):
        if j==i:continue
        # New-to-old or new-to-new once; old-to-old never needed as all historical anchors block.
        if j>=len(old_sequences) and j>i:continue
        if homolog(a,b): parents[find(i)]=find(j)
        total+=1
    if n%50==0:print('homology',n,len(new_sequences),flush=True)
blocked={find(i) for i in range(len(old_sequences))}
components=defaultdict(list)
for e in eligible:
    groups={find(lookup[s]) for s in e['sequences']}
    if len(groups)!=2: # Within-pair homolog would allow target identity copying.
        reasons['homologous_partners']+=1;continue
    if groups & blocked:
        reasons['historical_homology']+=1;continue
    key=tuple(sorted(groups))
    # Sharing either partner family links complexes, so collect candidate to union downstream.
    components[e['id']]=e

# Union complexes through either chain family or same PDB. One representative per component.
ids=sorted(components)
parents2=list(range(len(ids))); seen={}
def find2(i):
    while i!=parents2[i]:parents2[i]=parents2[parents2[i]];i=parents2[i]
    return i
for i,id_ in enumerate(ids):
    for s in components[id_]['sequences']:
        k=find(lookup[s])
        if k in seen:parents2[find2(i)]=find2(seen[k])
        else:seen[k]=i
families=defaultdict(list)
for i,id_ in enumerate(ids):families[find2(i)].append(id_)
def rank(id_):return sha(['rcsb-post-release-v1',id_])
representatives=[]
for group in families.values():
    chosen=min(group,key=rank)
    e=components[chosen].copy()
    e['family_id']=sha(sorted(group))[:20]
    e['family_member_ids']=sorted(group)
    e['rank']=rank(chosen)
    representatives.append(e)
representatives.sort(key=lambda e:e['rank'])
result={'schema':1,'source_catalog_sha256':NEW_SHA,'historical_catalog_sha256':OLD_SHA,
        'params':{'identity':.3,'coverage_both':.8,'matrix':'BLOSUM62','gap_open':-10,'gap_extension':-.5,
                  'rank_seed':'rcsb-post-release-v1'},'metadata_rejections':dict(reasons),
        'eligible_count':len(eligible),'comparison_count':total,
        'family_count':len(representatives),'representatives':representatives}
result['sha256']=sha(result)
(ROOT/'screened_families.json').write_text(canonical(result)+'\n')
print('complete',len(eligible),len(representatives),dict(reasons),result['sha256'])
