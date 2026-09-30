"""Retrieve PDB entry metadata for a deterministic post-release cohort screen."""
import hashlib
import json
import time
from pathlib import Path
from urllib.request import Request, urlopen

ROOT=Path('independent_sources')
search=json.load(open(ROOT/'rcsb_search_2024-06_2025-06.json'))
ids=[r['identifier'] for r in search['response']['result_set']]
query='''query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date} rcsb_entry_info{resolution_combined} polymer_entities{entity_poly{pdbx_seq_one_letter_code_can type} rcsb_polymer_entity_container_identifiers{entity_id auth_asym_ids asym_ids}}}}'''
out=[]
for start in range(0,len(ids),50):
    req=Request('https://data.rcsb.org/graphql',data=json.dumps({'query':query,'variables':{'ids':ids[start:start+50]}}).encode(),headers={'Content-Type':'application/json'})
    for attempt in range(4):
        try:
            with urlopen(req,timeout=90) as f: j=json.load(f)
            if 'errors' in j: raise ValueError(j['errors'])
            out.extend(j['data']['entries'])
            break
        except Exception:
            if attempt==3: raise
            time.sleep(2**attempt)
    print(start,len(out),flush=True)
raw=json.dumps({'source_query_sha256':hashlib.sha256(json.dumps(search['query'],sort_keys=True).encode()).hexdigest(),'entries':out},sort_keys=True,separators=(',',':'))
(ROOT/'rcsb_catalog.json').write_text(raw+'\n')
print(hashlib.sha256(raw.encode()).hexdigest(),len(out))
