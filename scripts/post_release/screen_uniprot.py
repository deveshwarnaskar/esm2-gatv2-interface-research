"""Extra PDB-family screen by UniProt accessions, before scoring models."""
from collections import Counter, defaultdict
import hashlib
import json
import re
import time
from pathlib import Path
from urllib.request import Request, urlopen

ROOT=Path('independent_sources')
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)
def sha(x):return hashlib.sha256(canonical(x).encode()).hexdigest()
screen=json.load(open(ROOT/'screened_families_extended.json'))
assert sha({k:v for k,v in screen.items() if k!='sha256'})==screen['sha256']
history=json.load(open(ROOT/'historical_exclusion_catalog.json'))
assert history['sha256']==screen['historical_catalog_sha256']

def clean(s):
    return {u.split('-')[0] for u in re.split(r'[,;\s|]+',str(s).upper())
            if re.fullmatch(r'[A-Z0-9]+(?:-[0-9]+)?',u)
            and u not in {'UNDEFINED','UNKNOWN','NONE','NAN','NA'}}

historical=set()
for row in history['records']:
    for role in ('uniprot_R','uniprot_L'):
        historical|=clean(row['official_row'].get(role,''))
reps=screen['representatives']; ids=[r['id'] for r in reps]
query='''query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id polymer_entities{rcsb_polymer_entity_container_identifiers{entity_id reference_sequence_identifiers{database_accession database_name}}}}}'''
responses=[]
for start in range(0,len(ids),50):
    req=Request('https://data.rcsb.org/graphql',data=json.dumps({'query':query,'variables':{'ids':ids[start:start+50]}}).encode(),headers={'Content-Type':'application/json'})
    for attempt in range(4):
        try:
            with urlopen(req,timeout=90) as f: result=json.load(f)
            if result.get('errors'):raise ValueError(result['errors'])
            responses.extend(result['data']['entries']);break
        except Exception:
            if attempt==3:raise
            time.sleep(2**attempt)
raw={'query':query,'response':responses}
(ROOT/'uniprot_api_snapshot.json').write_text(canonical(raw)+'\n')
fetched={e['rcsb_id']:e for e in responses if e}
if set(fetched)!=set(ids):raise ValueError('Incomplete RCSB UniProt response')
annotated=[]; exclusions=[]
for r in reps:
    entity_accessions=[]
    for entity in fetched[r['id']]['polymer_entities']:
        identifiers=entity['rcsb_polymer_entity_container_identifiers'].get('reference_sequence_identifiers') or []
        one=set().union(*(clean(x['database_accession']) for x in identifiers
                          if x['database_name'].lower()=='uniprot'))
        entity_accessions.append(one)
    if len(entity_accessions)!=2:raise ValueError('Wrong entity count')
    accession_union=set.union(*entity_accessions)
    if entity_accessions[0]&entity_accessions[1]:
        exclusions.append({'id':r['id'],'reason':'same UniProt in both entities',
                           'accessions':sorted(entity_accessions[0]&entity_accessions[1])})
    elif accession_union&historical:
        exclusions.append({'id':r['id'],'reason':'historical UniProt accession',
                           'accessions':sorted(accession_union&historical)})
    else:
        item=r.copy();item['uniprot_accessions']=sorted(accession_union)
        annotated.append(item)
parent=list(range(len(annotated)));seen={}
def find(i):
    while i!=parent[i]:parent[i]=parent[parent[i]];i=parent[i]
    return i
for i,r in enumerate(annotated):
    for accession in r['uniprot_accessions']:
        if accession in seen:parent[find(i)]=find(seen[accession])
        else:seen[accession]=i
groups=defaultdict(list)
for i,r in enumerate(annotated):groups[find(i)].append(r)
selected=[]
for group in groups.values():
    group.sort(key=lambda r:r['rank']);choice=group[0].copy()
    if len(group)>1:
        choice['family_id']=sha(sorted(r['id'] for r in group))[:20]
        choice['uniprot_linked_ids']=sorted(r['id'] for r in group)
        exclusions.extend({'id':r['id'],'reason':'new-family UniProt linkage',
                           'kept':choice['id']} for r in group[1:])
    selected.append(choice)
selected.sort(key=lambda r:r['rank'])
result={'schema':1,'source_catalog_sha256':screen['source_catalog_sha256'],
        'screened_families_sha256':screen['sha256'],
        'historical_catalog_sha256':history['sha256'],'uniprot_snapshot_sha256':sha(raw),
        'historical_uniprot_count':len(historical),'input_families':len(reps),
        'remaining_families':len(selected),'exclusions':exclusions,
        'representatives':selected}
result['sha256']=sha(result)
(ROOT/'screened_uniprot.json').write_text(canonical(result)+'\n')
print('UniProt screen',len(reps),len(selected),Counter(x['reason'] for x in exclusions),result['sha256'])
