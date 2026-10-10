"""Source identities and validation geometry only; never calculate prediction scores."""
from __future__ import annotations
import argparse,collections,csv,hashlib,io,json,zipfile
from pathlib import Path

AUTHOR_COMMIT='a78399cb50b44e9432c05757392d110845b579aa'
ARCHIVE_HASH='d8daf78ac4ce3b8d29654bfa53338034f3cf0b654dff348a6419f496ef28d45b'
FILES={'S07':'6d445ffef97dbff762c16baa868a87073d1ce662a7df4682cf973f6b03a05412','S08':'60b9f66875a19323bad0d6191f141d4ccc05ecdc33e0af4032a2f12415796912','S09':'26ce0e5451bc7456562f2bc58f4b7612aa1fbbe355ba0a0b9cf0edce459fc32f'}
AA=set('ACDEFGHIKLMNPQRSTVWY')

def mapping_metadata(raw: bytes):
    rows=list(csv.reader(io.StringIO(raw.decode('utf-8-sig'))))
    if not rows or any(len(r)!=2 for r in rows):raise ValueError('Malformed mapping')
    ids=[int(r[0]) for r in rows];seqs=[r[1] for r in rows]
    if len(set(ids))!=len(ids) or len(set(seqs))!=len(seqs):raise ValueError('Duplicate identity')
    if any(len(s)!=60 for s in seqs):raise ValueError('Unexpected length')
    wt=''.join(collections.Counter(s[j] for s in seqs).most_common(1)[0][0] for j in range(60))
    canonical={};counts=collections.Counter()
    for i,s in zip(ids,seqs):
        changes=[j for j,(a,b) in enumerate(zip(s,wt)) if a!=b]
        if len(changes)==1 and set(s)<=AA:
            counts['canonical_single']+=1;canonical[i]=changes[0]
        elif len(changes)==1 and s[changes[0]]=='*':counts['stop_single']+=1
        elif len(changes)==0:counts['wildtype']+=1
        else:counts['other']+=1
    if dict(counts)!={'canonical_single':1140,'stop_single':60,'wildtype':1}:raise ValueError(f'Unexpected mapping classes: {dict(counts)}')
    return canonical,dict(counts)

def assay_indices(raw: bytes):
    reader=csv.DictReader(io.StringIO(raw.decode('utf-8-sig')))
    if not reader.fieldnames or reader.fieldnames.count('index')!=1:raise ValueError('Unique named index missing')
    ids=[];serial=[]
    for r in reader:
        ids.append(int(r['index']))
        if '' in r:serial.append(int(r['']))
    if len(set(ids))!=len(ids):raise ValueError('Duplicate assay index')
    return set(ids),{'rows':len(ids),'named_index_is_contiguous_serial':ids==list(range(len(ids))),
                     'unnamed_serial_present':bool(serial),'unnamed_equals_named':serial==ids if serial else None}

def inner_source_count(partners):
    if not isinstance(partners,int) or partners<3:raise ValueError('At least three partners needed')
    return partners-2

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--source-dir',type=Path,required=True);ap.add_argument('--mapping-blob',required=True);ap.add_argument('--output',type=Path,required=True);ap.add_argument('--diagnostic-only',action='store_true',help='Preserve strict archive FAIL and inspect matching member metadata only; never score');args=ap.parse_args()
    raw=(args.source_dir/'index_variant_pairs.csv').read_bytes()
    blob=hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()
    if blob!=args.mapping_blob:raise ValueError('Author mapping Git blob mismatch')
    canonical,classes=mapping_metadata(raw)
    archive=(args.source_dir/'supplement.zip').read_bytes()
    actual_archive_hash=hashlib.sha256(archive).hexdigest()
    archive_matches=actual_archive_hash==ARCHIVE_HASH
    if not archive_matches and not args.diagnostic_only:raise ValueError('Supplement archive hash mismatch: frozen source check ABORT; use explicitly labeled metadata diagnostic only if required')
    meta={};sets=[]
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        for label,expected in FILES.items():
            name='pnas.2221163120.sd'+label[1:]+'.csv';data=z.read(name)
            if hashlib.sha256(data).hexdigest()!=expected:raise ValueError('Assay file hash mismatch')
            ids,m=assay_indices(data)
            if ids-set(range(1201)):raise ValueError('Assay index outside mapping')
            m.update(sha256=expected,missing_mapping_indices=sorted(set(range(1201))-ids));meta[label]=m;sets.append(ids)
    notebook=json.loads((args.source_dir/'normalization_and_fitting.ipynb').read_text())
    cells=[c['source'] for c in notebook['cells'] if c.get('cell_type')=='code' and any('handle.write(str(ind)' in x for x in c['source'])]
    if len(cells)!=3:raise ValueError('Original-index writer provenance missing')
    import xml.etree.ElementTree as ET
    article=ET.fromstring((args.source_dir/'paper.xml').read_bytes())
    methods=' '.join(''.join(p.itertext()) for p in article.iter('p'))
    for phrase in ('Dataset S7 (OmpR)','Dataset S8 (RstA)','Dataset S9 (CpxR)'):
        if phrase not in methods:raise ValueError('Assay label provenance missing: '+phrase)
    common=set.intersection(*sets);single=common&canonical.keys()
    sites=collections.Counter(canonical[i] for i in single)
    result={'status':'NESTED_ADAPTIVE_WEIGHT_CONFIRMATION_ABORT','architecture_scores_computed':False,'bootstrap_cis':None,
            'author_commit':AUTHOR_COMMIT,'mapping_git_blob':blob,'mapping_sha256':hashlib.sha256(raw).hexdigest(),
            'mapping_classes':classes,'expected_archive_sha256':ARCHIVE_HASH,'observed_archive_sha256':actual_archive_hash,
            'strict_frozen_archive_check':'PASS' if archive_matches else 'FAIL',
            'qualification_diagnostic_only':args.diagnostic_only,'assay_files_all_match_frozen_hashes':True,'assay_identity_metadata':meta,
            'common_mapping_indices':len(common),'common_canonical_single_substitutions':len(single),
            'complete_19_substitution_positions':sum(n==19 for n in sites.values()),'incomplete_positions':sum(n!=19 for n in sites.values()),
            'genuine_partners':3,'inner_training_siblings':inner_source_count(3),
            'hyperparameter_selection_identifiable':False,'reason':'P-2=1 source in inner validation: normalized source weight is always 1. Strict archive mismatch, if present, also aborts original frozen source admission.',
            'source_urls':{'author_mapping':'https://raw.githubusercontent.com/d-ghose/laub/'+AUTHOR_COMMIT+'/index_variant_pairs.csv','supplements':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10160972/supplementaryFiles'},
            'partner_labels_verified_separately_in_article':True,
            'index_provenance':{'fitting_notebook_emits_original_ind':True,'article_doi':'10.1073/pnas.2221163120','pmcid':'PMC10160972'},
            'provenance_caution':'Author identity map exists. Index coverage does not by itself prove that every published assay index retained original identity; inspect notebook and supplement label provenance.'}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(json.dumps(result,indent=2,sort_keys=True))

if __name__=='__main__':main()
