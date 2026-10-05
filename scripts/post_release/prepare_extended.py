"""Render and pin the post-release extension from the archived first-window code."""
import hashlib
import json
from pathlib import Path

SOURCE=Path('scripts/post_release')
DEST=Path('independent_sources')
DEST.mkdir(exist_ok=True)

def render(source, output, replacements):
    text=(SOURCE/source).read_text()
    for old,new in replacements:
        if old not in text:raise ValueError(f'Missing expected template string: {old}')
        text=text.replace(old,new)
    (DEST/output).write_text(text)

render('query_rcsb.py','query_rcsb_extended.py',[
    ('2025-06-01','2026-06-01'),
    ('rcsb_search_2024-06_2025-06.json','rcsb_search_2024-06_2026-06.json')])
render('fetch_catalog.py','fetch_catalog_extended.py',[
    ('rcsb_search_2024-06_2025-06.json','rcsb_search_2024-06_2026-06.json'),
    ('rcsb_catalog.json','rcsb_catalog_extended.json')])

def finish_catalog():
    catalog=json.loads((DEST/'rcsb_catalog_extended.json').read_text())
    canonical=json.dumps(catalog,sort_keys=True,separators=(',',':'))
    sha=hashlib.sha256(canonical.encode()).hexdigest()
    render('screen_families.py','screen_families_extended.py',[
        ('8f2709e2656ce7fe4ce16cedff95ff056ae0b2460b463d91540a20fdcc996dcc',sha),
        ('rcsb_catalog.json','rcsb_catalog_extended.json'),
        ('screened_families.json','screened_families_extended.json')])
    return sha

def finish_families():
    render('curate_assemblies.py','curate_assemblies_extended.py',[
        ('screened_families.json','screened_uniprot.json'),
        ('independent_manifest.json','independent_manifest_extended.json'),
        ('structure_audit.json','structure_audit_extended.json')])

if __name__=='__main__':
    import sys
    if len(sys.argv)!=2:raise SystemExit('use initial, catalog, or families')
    if sys.argv[1]=='initial':pass
    elif sys.argv[1]=='catalog':print(finish_catalog())
    elif sys.argv[1]=='families':finish_families()
    else:raise SystemExit('unknown phase')
