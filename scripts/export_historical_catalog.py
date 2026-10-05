"""Export exclusion keys only, without evaluating or copying holdout coordinates."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

HISTORICAL = [
    'results/pilot_manifest.json',
    'results/expanded_manifest.json',
    'results/diagnosis_cohort_20260929_446644d3018d/manifest.json.gz',
]

def canonical(x):
    return json.dumps(x, sort_keys=True, separators=(',', ':'), allow_nan=False)

def main(output):
    rows, documents = {}, []
    for name in HISTORICAL:
        path = Path(name)
        raw = gzip.open(path, 'rt').read() if path.suffix == '.gz' else path.read_text()
        doc = json.loads(raw)
        assert doc['payload']['schema_version'] == 1
        assert hashlib.sha256(canonical(doc['payload']).encode()).hexdigest() == doc['sha256']
        documents.append({'path':name,'sha256':doc['sha256'],'count':len(doc['payload']['records'])})
        for r in doc['payload']['records']:
            rows[r['example_id']] = {
                'id':r['example_id'], 'pdb_id':r['pdb_id'],
                'cluster_id':r['cluster_id'],
                'official_row':r['provenance'].get('official_row', {}),
                'sequences':[r[role]['sequence'] for role in ('target','binder')],
                'source_hashes':r['source_hashes'],
            }
    result={'schema':1,'source_documents':documents,'exclusion_only':True,
            'records':sorted(rows.values(),key=lambda x:x['id'])}
    result['sha256']=hashlib.sha256(canonical(result).encode()).hexdigest()
    Path(output).write_text(canonical(result)+'\n')
    print(canonical({'sha256':result['sha256'],'count':len(rows),'source_documents':documents}))

if __name__ == '__main__':
    p=argparse.ArgumentParser(); p.add_argument('--output',required=True)
    main(p.parse_args().output)
