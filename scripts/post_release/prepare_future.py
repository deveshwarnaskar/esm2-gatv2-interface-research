"""Freeze a second, score-naive post-release cohort disjoint from the first.

Renders the audited first-cohort scripts, changing only source window, stronger
domain homology, augmented exclusions and requested count. The generated
scripts and all API responses are uploaded even if the feasibility gate fails.
"""
import hashlib
import json
from pathlib import Path

SRC=Path('template_sources'); DST=Path('future_sources');DST.mkdir(exist_ok=True)
def canonical(v):return json.dumps(v,sort_keys=True,separators=(',',':'),allow_nan=False)
def sha(v):return hashlib.sha256(canonical(v).encode()).hexdigest()
def render(source, name, changes):
    t=(SRC/source).read_text()
    for before,after in changes:
        if before not in t:raise ValueError(f'{source}: missing {before}')
        t=t.replace(before,after)
    (DST/name).write_text(t)

def initial():
    history=json.loads((SRC/'historical_exclusion_catalog.json').read_text())
    prior=json.loads((SRC/'independent_manifest_extended.json').read_text())
    families=json.loads((SRC/'screened_uniprot.json').read_text())
    assert sha({k:v for k,v in history.items() if k!='sha256'})==history['sha256']
    assert sha(prior['payload'])==prior['sha256']
    lookup={r['id']:r for r in families['representatives']}
    assert len(prior['payload']['records'])==64
    history['source_documents'].append({'source':'first post-release locked cohort',
                                         'sha256':prior['sha256']})
    for r in prior['payload']['records']:
        accessions=lookup[r['pdb_id']]['uniprot_accessions']
        history['records'].append({'pdb_id':r['pdb_id'],
              'sequences':[r['target']['sequence'],r['binder']['sequence']],
              'official_row':{'uniprot_R':','.join(accessions),
                              'uniprot_L':','.join(accessions)}})
    history['sha256']=sha({k:v for k,v in history.items() if k!='sha256'})
    (DST/'historical_exclusion_catalog.json').write_text(canonical(history)+'\n')
    render('query_rcsb_extended.py','query_rcsb_future.py',[
       ('independent_sources/','future_sources/'),
       ('2026-06-01','2026-10-01'),
       ('rcsb_search_2024-06_2026-06.json','rcsb_search_2024-06_2026-10.json')])
    render('fetch_catalog_extended.py','fetch_catalog_future.py',[
       ("Path('independent_sources')","Path('future_sources')"),
       ('rcsb_search_2024-06_2026-06.json','rcsb_search_2024-06_2026-10.json'),
       ('rcsb_catalog_extended.json','rcsb_catalog_future.json')])
    print('augmented exclusion',len(history['records']),history['sha256'])

def catalog():
    catalog=json.loads((DST/'rcsb_catalog_future.json').read_text())
    catalog_sha=sha(catalog)
    history=json.loads((DST/'historical_exclusion_catalog.json').read_text())
    render('screen_families_extended.py','screen_families_future.py',[
       ("Path('independent_sources')","Path('future_sources')"),
       ('066c747f0d006144499d39cc0d1bdf139366dfa8d1e414a617c1a30f96fd3956',catalog_sha),
       ('507fbbb13640b3a474cf18384f0fb77aed99429130bd0103a460e021bae111f5',history['sha256']),
       ('rcsb_catalog_extended.json','rcsb_catalog_future.json'),
       ('screened_families_extended.json','screened_families_future.json'),
       ('if min(len(a),len(b))/max(len(a),len(b))<.80:return False',
        'if min(len(a),len(b))/max(len(a),len(b))<.40:return False'),
       ('return aligned/len(a)>=.8 and aligned/len(b)>=.8 and matches/aligned>=.30 if aligned else False',
        'return bool(aligned and ((aligned/len(a)>=.8 and aligned/len(b)>=.8 and matches/aligned>=.30) or (aligned>=40 and aligned/min(len(a),len(b))>=.8 and aligned/max(len(a),len(b))>=.4 and matches/aligned>=.40)))'),
       ("'coverage_both':.8", "'coverage_both':.8,'domain_identity':.4,'domain_min_aligned':40,'domain_shorter_coverage':.8,'domain_longer_coverage':.4")])
    print('source catalog',catalog_sha)

def families():
    text=Path('scripts/post_release/screen_uniprot.py').read_text()
    for before,after in [("Path('independent_sources')","Path('future_sources')"),
                         ('screened_families_extended.json','screened_families_future.json'),
                         ('screened_uniprot.json','screened_uniprot_future.json')]:
        if before not in text:raise ValueError(before)
        text=text.replace(before,after)
    (DST/'screen_uniprot_future.py').write_text(text)
    render('curate_assemblies_extended.py','curate_assemblies_future.py',[
       ("Path('independent_sources')","Path('future_sources')"),
       ('screened_uniprot.json','screened_uniprot_future.json'),
       ('independent_manifest_extended.json','independent_manifest_future.json'),
       ('structure_audit_extended.json','structure_audit_future.json'),
       ('target_count=64','target_count=24')])

if __name__=='__main__':
    import sys
    {'initial':initial,'catalog':catalog,'families':families}[sys.argv[1]]()
