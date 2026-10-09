"""Crosswalk final inferred-energy labels to pinned direct phenotype identities.

Read-only. Does not reinterpret inferred labels as independent measured controls.
"""
import hashlib
import io
import json
import math
import sys
import xml.etree.ElementTree as ET
import zipfile
from inspect_pdz_release import ROOT
from audit_pdz_matched_quality import COHORTS, load_sources, reference, prepare

EXPECTED = '49e3bfacb44ba4206c8dba72d6e6202e38a97a90ec0d7ce4a270ba13bb36c1cc'
NS = {'x':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}


def column(reference):
    n=0
    for c in reference:
        if not c.isalpha():
            break
        n=26*n+ord(c)-64
    return n-1


def workbook_rows(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            root=ET.fromstring(z.read('xl/sharedStrings.xml'))
            strings=[''.join(n.itertext()) for n in root.findall('x:si',NS)]
        book=ET.fromstring(z.read('xl/workbook.xml'))
        sheets=book.find('x:sheets',NS)
        sheet=next(s for s in sheets if s.attrib['name']=='tableS5')
        relid=sheet.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']
        rels=ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))
        target=next(r.attrib['Target'] for r in rels if r.attrib['Id']==relid)
        path=target.lstrip('/') if target.startswith('/') else 'xl/'+target
        root=ET.fromstring(z.read(path))
        rows=[]
        for row in root.findall('x:sheetData/x:row',NS):
            cells={}
            for c in row.findall('x:c',NS):
                val=c.find('x:v',NS)
                text=val.text if val is not None else ''
                if c.attrib.get('t')=='s':
                    text=strings[int(text)]
                elif c.attrib.get('t')=='inlineStr':
                    text=''.join(c.find('x:is',NS).itertext())
                cells[column(c.attrib['r'])]=text
            rows.append(cells)
    header=rows[0]
    return [{name:r.get(i,'') for i,name in header.items()} for r in rows[1:]]


def main():
    if len(sys.argv)!=2:
        raise ValueError('Pass the read-only final Supplementary Data 5 workbook path')
    raw=open(sys.argv[1],'rb').read()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        raise ValueError('Final inferred-energy workbook hash differs from concurrent source pin')
    entries=workbook_rows(raw)
    assays={}
    for row in entries:
        lib=row['library']
        key=row['WT_aa']+str(int(float(row['Pos'])))+row['Mut']
        ddg=float(row['ddg'])
        if not math.isfinite(ddg):
            continue
        if key in assays.setdefault(lib,{}):
            raise ValueError('Duplicate inferred-energy key')
        assays[lib][key]=ddg
    tables,hashes=load_sources()
    report={'schema_version':1,'novelty_claim':'NONE','final_inferred_workbook_sha256':EXPECTED,
            'direct_phenotype_member_sha256':hashes,'raw_mutations_or_scores_redistributed':False,
            'domains':[]}
    for domain,targets in COHORTS.items():
        wt=reference(tables[domain])
        sources=[prepare(tables[lib],wt)[0] for lib in (domain,)+targets]
        target_direct=set(sources[1])&set(sources[2])
        triple=target_direct&set(sources[0])
        direct_two={k[1] for k in target_direct}
        direct_three={k[1] for k in triple}
        direct_quality={k[1] for k in sources[0]}
        inferred_two=set(assays[targets[0]])&set(assays[targets[1]])
        inferred_three=inferred_two&set(assays[domain+'_abundance'])
        report['domains'].append({'domain':domain,
            'source_inferred_paired_substitutions':len(inferred_two),
            'source_inferred_pairs_with_folding_label':len(inferred_three),
            'direct_original_background_two_target_distinct_substitutions':len(direct_two),
            'direct_original_background_triple_distinct_substitutions':len(direct_three),
            'inferred_triples_also_direct_original_background_triples':len(inferred_three&direct_three),
            'inferred_triples_without_direct_original_background_triples':len(inferred_three-direct_three),
            'inferred_triples_with_direct_original_background_abundance':len(inferred_three&direct_quality),
            'inferred_triples_without_direct_original_background_abundance':len(inferred_three-direct_quality),
            'direct_triples_missing_final_inferred_triple':len(direct_three-inferred_three)})
    report['interpretation']='inferred-energy coverage is larger than directly observed original-background phenotype coverage; these are distinct supervision types'
    report['limits']=['crosswalk compares a 2025 archive to final 2026 supplementary energy labels',
                      'missing direct entries can still have double-mutant or background measurements supporting inference',
                      'does not reject the source inference or claim final raw-phenotype tables have identical coverage',
                      'one PDZ family; no clean-family or causal-identification claim']
    text=json.dumps(report,indent=2,sort_keys=True)+'\n'
    (ROOT/'supervision_count_crosswalk.json').write_text(text)
    print('AUDIT_JSON_BEGIN')
    print(text)
    print('AUDIT_JSON_END')


if __name__=='__main__':
    main()
