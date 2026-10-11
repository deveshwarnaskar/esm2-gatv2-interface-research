#!/usr/bin/env python3
from __future__ import annotations
import argparse, hashlib, json, math
from pathlib import Path
import openpyxl

CYCLINS=('CyclinD1','CyclinD2','CyclinD3','CyclinE1','CyclinE2','CyclinA1','CyclinA2','CyclinB1','CyclinB2','CyclinB3','CyclinF')
SCORE_COLS=tuple(f'{c}_SIMBA_score' for c in CYCLINS)
AA=set('ACDEFGHIKLMNPQRSTVWY')

def sha256_file(p: Path):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''): h.update(b)
    return h.hexdigest()

def finite(v):
    return isinstance(v,(int,float)) and not isinstance(v,bool) and math.isfinite(float(v))

def hamming1(a,b):
    return len(a)==len(b) and sum(x!=y for x,y in zip(a,b))==1

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--data4',required=True); ap.add_argument('--output',required=True); a=ap.parse_args()
    p=Path(a.data4); wb=openpyxl.load_workbook(p,read_only=True,data_only=True); ws=wb['libraries combined']
    hdr=[c.value for c in next(ws.iter_rows(min_row=1,max_row=1))]; ix={str(v):i for i,v in enumerate(hdr)}
    required=['peptide','protein','Design_Category','notes_re_parent_source_match',*SCORE_COLS]
    miss=[x for x in required if x not in ix]
    if miss: raise RuntimeError(f'missing required columns: {miss}')

    # Schema diagnostics use only metadata strings and non-missingness; no score magnitudes are emitted.
    category_counts={}; parent_shape_counts={}; metadata_examples={}
    raw=[]
    for row in ws.iter_rows(min_row=2,values_only=True):
        cat=str(row[ix['Design_Category']] or '').strip()
        pep=str(row[ix['peptide']] or '').strip().upper()
        parent=str(row[ix['notes_re_parent_source_match']] or '').strip().upper()
        protein=str(row[ix['protein']] or '').strip()
        category_counts[cat]=category_counts.get(cat,0)+1
        parent_shape_counts[str(len(parent))]=parent_shape_counts.get(str(len(parent)),0)+1
        if cat not in metadata_examples and len(metadata_examples)<30:
            metadata_examples[cat]={'peptide_length':len(pep),'parent_field_length':len(parent),'parent_field_sha256':hashlib.sha256(parent.encode()).hexdigest() if parent else None,'protein':protein}
        raw.append((cat,pep,parent,protein,row))

    # The author's notes_re_parent_source_match field is the explicit parent sequence for the mutational libraries.
    # Accept categories containing either 'satur' or 'mutagen' while excluding explicit alanine-only scans.
    groups={}
    accepted_categories=set()
    for cat,pep,parent,protein,row in raw:
        lc=cat.lower()
        if not (('satur' in lc or 'mutagen' in lc) and 'ala' not in lc):
            continue
        if len(parent)!=13 or len(pep)!=13 or not set(parent)<=AA or not set(pep)<=AA:
            continue
        if not hamming1(pep,parent):
            continue
        accepted_categories.add(cat)
        complete=all(finite(row[ix[c]]) for c in SCORE_COLS)
        key=(protein,parent)
        g=groups.setdefault(key,{'protein':protein,'parent_sha256':hashlib.sha256(parent.encode()).hexdigest(),'parent_length':len(parent),'single_aa_rows':0,'complete_all11':0,'variant_hashes':set()})
        g['single_aa_rows']+=1
        if complete:
            g['complete_all11']+=1
            g['variant_hashes'].add(hashlib.sha256(pep.encode()).hexdigest())

    outgroups=[]
    for g in groups.values():
        g=dict(g); g['distinct_complete_variants']=len(g.pop('variant_hashes')); outgroups.append(g)
    outgroups.sort(key=lambda g:(g['protein'],g['parent_sha256']))
    qualifying=[g for g in outgroups if g['distinct_complete_variants']>=100]
    for g in qualifying:
        g['canonical_identifier_sha256']=hashlib.sha256((g['protein']+'|'+g['parent_sha256']).encode()).hexdigest()
    qualifying.sort(key=lambda g:g['canonical_identifier_sha256'])
    selected=qualifying[0] if qualifying else None

    result={
        'status':'CYCLIN_PARENT_QUALIFICATION_PASS' if selected else 'CYCLIN_PARENT_QUALIFICATION_FAIL',
        'outcome_blind':True,'score_magnitudes_emitted':False,'data4_sha256':sha256_file(p),
        'minimum_common_variants':100,'category_counts':category_counts,'parent_field_length_counts':parent_shape_counts,
        'metadata_examples':metadata_examples,'accepted_categories':sorted(accepted_categories),
        'n_candidate_parent_groups':len(outgroups),'qualifying_parents':qualifying,'selected_parent':selected
    }
    q=Path(a.output); q.parent.mkdir(parents=True,exist_ok=True); q.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=='__main__': main()
